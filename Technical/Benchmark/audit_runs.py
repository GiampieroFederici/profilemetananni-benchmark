"""Rebuild per-stage memory, filter counts and instrument diagnostics from 17 archived runs."""
import argparse,csv,io,json,math,statistics,sys
from pathlib import Path
BASE=Path(__file__).resolve().parent

def check(cond,detail):
    if not cond:raise ValueError(detail)
def read(p):
    return p.read_text(encoding="utf-8-sig")
def table(p):
    return list(csv.DictReader(io.StringIO(read(p)),delimiter="\t"))
def js(p):return json.loads(read(p))
def lines(p):return [json.loads(x) for x in read(p).splitlines()]
def emit(rows):
    buffer=io.StringIO()
    csv.writer(buffer,delimiter="\t",lineterminator="\n").writerows(rows)
    return buffer.getvalue()

def main(out):
    filters=[["Run ID","Accession","Raw pairs","After fastp","Animal reference","After animal filter","After human filter","Retained (%)"]]
    diagnostics=[["Run ID","Start (ISO)","End (ISO)","Boot group","Kraken threads","Library mapped","Cache files","Pages after eviction","16 MiB probe (s)","Nominal period (s)","Largest trace gap (s)","Initial free minus minimum sampled free (bytes)","Whole PSS max (KiB)","Time to profiles (s)","MetaPhlAn (s)","Kraken + Bracken (s)","Wrapper-window samples","Wrapper-window max tree PSS (KiB)"]]
    stages=[["Run ID","Stage","PSS samples","Sampled PSS maximum (KiB)","Local control-group samples","Sampled local control-group maximum (bytes)"]]
    data={}
    for d in sorted((BASE/"runs").glob("F2_*")):
        key=d.name
        local=key.startswith("F2_W")
        info=js(d/"esito.json")
        m=js(d/"misura.json")
        n=js(d/"node.json")
        sample=info["campione"]
        check(info["id"]==key and info["completa"] and m["uscita"]==0 and m["arresto"] is None,key)
        fast=js(d/(sample+"_fastp.json"))
        before,after=[fast[k]["total_reads"] for k in ("before_filtering","after_filtering")]
        check(before%2==after%2==0,key)
        number=after//2
        animal="NA"
        animal_count="NA"
        for p in sorted(d.glob("*.coppie.tsv"),key=lambda p:("homo_sapiens" in p.name,p.name)):
            records=table(p)
            check(len(records)==1 and int(records[0]["entrate"])==number,(key,p))
            number=int(records[0]["tenute"])
            if "homo_sapiens" not in p.name:
                animal=p.name.split(".")[1]
                animal_count=number
        check(number==js(d/"post_ospite.json")["coppie"] and len(list(d.glob("*.homo_sapiens.coppie.tsv")))==1,key)
        check((animal=="NA")== (sample=="ERR2984773"),key)
        row=[sample,before//2,after//2,animal,animal_count,number,round(200*number/before,6)]
        check(data.setdefault(sample,row)==row,key)
        filters.append([key]+row)
        trace=table(d/"memoria.tsv")
        pts=[(float(x["s"]),int(x["PSS_KiB"])) for x in trace]
        top=max(y for x,y in pts)
        check(len(pts)==m["campioni_PSS_validi"] and top==m["picco_PSS_campionato_KiB"]["Pss"],key)
        gaps=[y[0]-x[0] for x,y in zip(pts,pts[1:])]
        check(min(gaps)>0,key)
        t0=m["monotono_avvio"]
        ev={(x["fase"],x["evento"]):x["monotono_s"] for x in lines(d/"eventi_cronometro.jsonl")}
        group=table(d/"memoria_gruppo.tsv") if local else []
        if local:
            for c in (m["cgroup_prima"],m["cgroup_dopo"]):
                check(c["memory.max"]==str(8*2**30) and c["memory.swap.max"]=="0" and c["memory.swap.peak"]=="0",key)
            check(n["memoria_KiB"]["SwapTotal"]==0 and all(int(x["oom"])==int(x["oom_kill"])==int(x["memory_swap_peak"])==0 for x in group),key)
        durations=[]
        for stage,label in [("metaphlan","MetaPhlAn"),("kraken","Kraken 2 with Bracken")]:
            start,end=ev[stage,"inizio"],ev[stage,"chiusura_tabella"]
            durations.append(end-start)
            check(abs(end-start-m["secondi_per_motore"][stage])<1e-6,key)
            q=[y for x,y in pts if start<=x+t0<end]
            c=[int(x["memory_current"]) for x in group if start<=float(x["monotono_s"])<end]
            check(q and (c or not local),key)
            stages.append([key,label,len(q),max(q),len(c) if local else "",max(c) if local else ""])
        total=max(ev[x,"chiusura_tabella"] for x in ("metaphlan","kraken"))-ev["pulizia","inizio"]
        check(abs(total-m["tempo_fino_alle_due_tabelle_s"])<1e-6,key)
        cache=table(d/"cache.tsv")
        pages=sum(int(row["residenti_dopo"]) for row in cache)
        check(pages==0 and all(row["entro_soglia"]=="True" for row in cache),key)
        proc=lines(d/"processi.jsonl")
        kr=[q for q in proc if q["comm"]=="classify"]
        check(kr and all(q["cpu"]==[0,1,2,3] and q["libreria_pmn_mappata"]==local for q in kr),key)
        threads={int(q["argv"][q["argv"].index("-p")+1]) for q in kr}
        check(threads=={16 if local else 4} and all("-M" in q["argv"] for q in kr),key)
        wraps=[x["s"] for x in proc if any(Path(arg).name=="metaphlan_mapout.py" for arg in x["argv"][:3])]
        check(bool(wraps)==(info["braccio"]=="B"),key)
        window=[k for s,k in pts if wraps and s+0.00000051>=min(wraps) and s+t0<ev["metaphlan","chiusura_tabella"]]
        io16=js(d/"lettura_tecnica.json")
        check(io16["byte"]==16*2**20,key)
        before_free=js(d/"disco_prima.json")["libero_byte"]
        sampled_min=min(int(row["libero_byte"]) for row in trace)
        check(sampled_min>=m["minimo_disco_libero_byte"],key)
        diagnostics.append([key,info["inizio"],info["fine"],n["boot_group"],threads.pop(),local,len(cache),pages,
             round(io16["secondi"],6),m["periodo_PSS_s"],round(max(gaps),6),before_free-sampled_min,top,round(total,6),
             *[round(v,6) for v in durations],len(window) if wraps else "",max(window) if window else ""])
    check(len(data)==5 and len(stages)==35 and len(filters)==len(diagnostics)==18,"run counts")
    check(emit(stages)==read(BASE.parent/"Stage_Memory.tsv"),"Stage_Memory.tsv")
    if out is not None:out.mkdir(parents=True,exist_ok=False)
    for name,rows in (("filters.tsv",filters),("run_diagnostics.tsv",diagnostics),("Stage_Memory.tsv",stages)):
        if out is not None:
            (out/name).write_text(emit(rows),encoding="utf-8",newline="\n")
        elif name!="Stage_Memory.tsv":
            check(emit(rows)==read(BASE/name),name)
    print("17 historical runs, 5 inputs and 34 stage rows verified against telemetry.")
if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write",type=Path,help="New directory for regenerated TSVs")
    main(ap.parse_args().write)
