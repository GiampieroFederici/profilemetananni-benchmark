"""Una corsa autorizzata. Ogni tentativo occupa una nuova cartella identificabile."""
import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import traceback
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

from misura_fase2 import measure
from prevolo import cache, ingressi, io_probe, json_file, machine, params, riferimenti

HERE = Path(__file__).resolve().parent
ROME = ZoneInfo("Europe/Rome")
HOSTS = {"SRR4875279":"sus_scrofa","SRR4875292":"sus_scrofa","ERR4757815":"bos_taurus",
         "ERR4757841":"bos_taurus","ERR2984773":None}


def mount_id(path):
    result = subprocess.check_output(["findmnt", "-rn", "-o", "ID", "-T", str(path)], text=True)
    return int(result.strip())


def paired(f1, f2):
    with gzip.open(f1,"rb") as left, gzip.open(f2,"rb") as right:
        while True:
            a, b = left.readline(), right.readline()
            if not (a or b):
                return
            rec = []
            ids = []
            for h, f, mate in ((a,left,b"1"),(b,right,b"2")):
                seq, plus, qual = f.readline(), f.readline(), f.readline()
                if not (h.startswith(b"@") and plus.startswith(b"+") and seq.strip()
                        and len(seq.rstrip(b"\r\n")) == len(qual.rstrip(b"\r\n"))):
                    raise ValueError("Record post-ospite irregolare")
                name = h[1:].split(None,1)[0]
                if name.endswith((b"/1",b"/2")):
                    if not name.endswith(b"/"+mate):
                        raise ValueError("Mate post-ospite invertiti")
                    name = name[:-2]
                ids.append(name)
                rec.append(h+seq+plus+qual)
            if ids[0] != ids[1]:
                raise ValueError("Nomi R1 e R2 post-ospite discordanti")
            yield rec


def verify_outputs(out, sample, arm, m):
    work=out/"pmn_work"
    raw=work/"nonhost"
    h1,h2=hashlib.sha256(),hashlib.sha256()
    n=0
    for a,b in paired(raw/(sample+"_nonhost_1.fastq.gz"),raw/(sample+"_nonhost_2.fastq.gz")):
        h1.update(a)
        h2.update(b)
        n+=1
    post=dict(coppie=n,R1_sha256_decompresso=h1.hexdigest(),R2_sha256_decompresso=h2.hexdigest())
    json_file(out/"post_ospite.json",post)
    if not n:
        raise ValueError("Nessuna coppia post-ospite")
    meta = work/"metaphlan"/(sample+"_profile.txt")
    brk = work/"kraken"/(sample+".bracken")
    krep = work/"kraken"/(sample+".k2report")
    lines=meta.read_text().splitlines()
    if (not lines or lines[0].strip()!="#mpa_vJan25_CHOCOPhlAnSGB_202503" or
        not any(x.startswith("#clade_name\tNCBI_tax_id\trelative_abundance") for x in lines)
        or f"#SampleID\t{sample}" not in lines or f"#{2*n} reads processed" not in lines):
        raise ValueError("Metadati MetaPhlAn incompatibili con i FASTQ")
    species=0
    unk=None
    for line in lines:
        if line.startswith("#"):
            continue
        name, _, abundance, *_ = line.split("\t")
        val=float(abundance)
        if not 0<=val<=100:
            raise ValueError("Abbondanza MetaPhlAn non valida")
        species+=name.split("|")[-1].startswith("s__")
        if name=="UNCLASSIFIED":
            unk=val
    with brk.open() as f:
        rd=csv.DictReader(f,delimiter="\t")
        if rd.fieldnames!=["name","taxonomy_id","taxonomy_lvl","kraken_assigned_reads","added_reads","new_est_reads","fraction_total_reads"]:
            raise ValueError("Intestazione Bracken inattesa")
        rows=list(rd)
        if len({r["taxonomy_id"] for r in rows})!=len(rows) or any(r["taxonomy_lvl"]!="S" for r in rows):
            raise ValueError("ID o livello Bracken incompatibili")
        denom=sum(int(r["new_est_reads"]) for r in rows)
    rcounts={}
    for line in krep.read_text().splitlines():
        _,count,_,level,taxid,_=line.split("\t",5)
        if (level,taxid) in {("U","0"),("R","1")}:
            rcounts[level]=int(count)
    if rcounts.get("R",0)+rcounts.get("U",0)!=n:
        raise ValueError("Radice Kraken più non classificati discordanti con i FASTQ")
    native=[meta,brk,krep]
    if arm=="B":
        native += [out/"risultati"/"tabelle"/n for n in ("metaphlan_matrix.tsv","kraken_matrix_taxa.tsv","parameters.tsv")]
    fingerprints={}
    for p in native:
        if not p.is_file() or p.stat().st_size==0:
            raise ValueError(f"Uscita richiesta assente {p.name}")
        with p.open("rb") as f:
            fingerprints[str(p.relative_to(out))]=hashlib.file_digest(f,"sha256").hexdigest()
    before=m["cgroup_prima"].get("memory.events","")
    after=m["cgroup_dopo"].get("memory.events","")
    def oom(s):
        return {k:int(v) for k,v in (l.split() for l in s.splitlines()) if k in {"oom","oom_kill","oom_group_kill"}}
    ob,oa=oom(before),oom(after)
    if not ob or ob!=oa:
        raise ValueError("Eventi OOM aumentati o non disponibili nel cgroup osservato")
    if not m.get("tempo_fino_alle_due_tabelle_s") or not m.get("campioni_PSS_validi"):
        raise ValueError("Tempi dei profili o PSS mancanti")
    actual=[json.loads(line) for line in (out/"processi.jsonl").read_text().splitlines()]
    def has_option(args, values, n):
        return any(a in values and b==n for a,b in zip(args,args[1:]))
    def program(row, names):
        return any(Path(arg).name in names for arg in row["argv"][:4])
    bowtie=[r for r in actual if program(r,{"bowtie2","bowtie2-align-s","bowtie2-align-l"})]
    kraken=[r for r in actual if program(r,{"kraken2","classify","k2","kraken2-classify"})]
    expected_cpu=json.loads((out/"nodo.json").read_text())["affinità_corsa"]
    if not any(has_option(r["argv"],{"-p","--threads"},"4") for r in bowtie):
        raise ValueError("Manca evidenza di Bowtie 2 a quattro thread")
    if not any(has_option(r["argv"],{"--threads","-p"},"16") for r in kraken):
        raise ValueError("Manca evidenza di Kraken a sedici thread")
    if any(r["cpu"]!=expected_cpu for r in bowtie+kraken):
        raise ValueError("Affinità effettiva non corrispondente")
    preload=any(r["libreria_pmn_mappata"] is True for r in kraken)
    if arm=="B":
        if not preload:
            raise ValueError("Caricamento della libreria PMN non osservato")
        events=[json.loads(l) for l in (out/"stdout.log").read_text().splitlines() if l.startswith("{")]
        if not events or events[-1].get("tipo")!="fine" or events[-1].get("esito")!="ok":
            raise ValueError("Conferma finale del motore PMN mancante")
    elif preload:
        raise ValueError("Libreria PMN caricata in A")
    return dict(**post,specie_MetaPhlAn=species,percentuale_UNCLASSIFIED_MetaPhlAn=unk,
                specie_Bracken=len(rows),denominatore_Bracken_new_est_reads=denom,Kraken_classificate=rcounts.get("R",0),
                Kraken_non_classificate=rcounts.get("U",0),sha256_uscite=fingerprints,oom_prima=ob,oom_dopo=oa,
                cpu=expected_cpu,thread_Bowtie2=4,thread_Kraken=16,libreria_pmn_mappata=preload)


def main(args):
    sample, arm = args.campione,args.braccio
    if not re.fullmatch(r"[A-Za-z0-9_]{3,110}",args.id):
        raise ValueError("ID del tentativo non valido")
    if args.wsl and (arm!="B" or sample not in {"SRR4875279","SRR4875292","ERR4757815"}):
        raise ValueError("Prova WSL fuori dal pannello previsto")
    out=args.uscite.resolve()/args.id
    out.mkdir(parents=True,exist_ok=False)
    state=dict(id=args.id,campione=sample,braccio=arm,piattaforma="WSL" if args.wsl else "Colab",
               inizio=datetime.now(ROME).isoformat(),completa=False)
    try:
        env=params(args.pmn_home)
        host=machine(env,args.wsl)
        json_file(out/"nodo.json",host)
        if host["boot"]!=args.boot:
            raise RuntimeError("Il nodo è cambiato dal controllo iniziale")
        standard=None if args.wsl else args.standard.resolve(strict=True)
        raw,disk=ingressi(sample,args.letture,args.attesi,out)
        disk["libero_byte"]=shutil.disk_usage(out).free
        disk["filesystem"]=subprocess.check_output(["findmnt","-no","SOURCE,FSTYPE,TARGET","-T",str(out)],text=True).strip()
        disk["id_montaggio_uscita"] = mount_id(out)
        disk["id_montaggio_ingressi"] = {p.name: mount_id(p) for p in raw}
        json_file(out/"disco_prima.json",disk)
        if disk["libero_byte"]<disk["soglia_byte"]:
            raise OSError("Disco insufficiente prima della corsa")
        if set(disk["id_montaggio_ingressi"].values()) != {disk["id_montaggio_uscita"]}:
            raise RuntimeError("Letture e uscita non sullo stesso storage della macchina")
        rd=out/"reads"; rd.mkdir()
        links = {}
        free_before = shutil.disk_usage(out).free
        for p in raw:
            target = rd / p.name
            previous_links = p.stat().st_nlink
            os.link(p, target)
            original, linked = p.stat(), target.stat()
            links[p.name] = dict(origine=[original.st_dev, original.st_ino],
                                 collegamento=[linked.st_dev, linked.st_ino], stesso_file=p.samefile(target),
                                 nlink_prima=previous_links, nlink_dopo=original.st_nlink, nlink_destinazione=linked.st_nlink)
        json_file(out/"collegamenti_letture.json", dict(ingressi=links, libero_prima=free_before,
                                                       libero_dopo=shutil.disk_usage(out).free))
        if not all(row["stesso_file"] and row["nlink_dopo"] >= 2 for row in links.values()):
            raise RuntimeError("Il collegamento FASTQ non identifica il file originale")
        animal=HOSTS[sample]
        config=dict(language="it",data_source="local",project_name=sample,hosts=[animal] if animal else [],
                    filter_human=True,host_sensitivity="very-sensitive-local",
                    paths=dict(layout="managed",work_dir="./pmn_work",local_reads_dir=str(rd),srr_list=""),
                    profiling=dict(tool="both",metaphlan_index="mpa_vJan25_CHOCOPhlAnSGB_202503",kraken_confidence=0.5,
                                   bracken_readlen=150,bracken_min_reads=10,abundance_threshold_pct=0.1),
                    motore=dict(metaphlan_modo="fette",kraken_db="completo",virus=False,processori=4),
                    execution=dict(scheduler="local",threads=4),cleanup=dict(keep_trimmed=False,keep_host_reads=False),
                    triage=dict(enabled=False),analysis=dict(biomni=dict(enabled=False)),
                    app=dict(prodotto={"sus_scrofa":"maiale","bos_taurus":"latte",None:"altro"}[animal],
                             cartella_read=str(rd),scelte=True))
        json_file(out/"config.yaml",config)  # JSON è anche YAML valido.
        cmd=(["bash",str(HERE/"classica.sh"),sample] if arm=="A" else
             [str(args.pmn_home/"bin/pmn-motore"),"esegui","--progetto",str(out/"config.yaml")])
        cmd=["taskset","-c",",".join(map(str,host["affinità_corsa"]))]+cmd
        job_env={**os.environ,"PMN_HOME":str(args.pmn_home),"LC_ALL":"C.UTF-8","PYTHONUNBUFFERED":"1",
                 "PMN_STANDARD":str(standard or ""),"BASH_ENV":str(HERE/"traccia_comandi.sh")}
        for k in ("LD_PRELOAD","PMN_KEEP_K2OUT","PMN_CASUALE","PMN_BT2_MM"):
            job_env.pop(k,None)
        json_file(out/"comando.json",dict(argv=cmd,pmn_home=str(args.pmn_home),standard=str(standard or ""),
                                        eseguibili={k:str(v) for k,v in env.items()},cwd=str(out)))
        json_file(out/"lettura_tecnica.json",io_probe(out.parent/"file_tecnico_16MiB.bin"))
        refs=riferimenti(env,standard)
        lib=args.pmn_home/"lib/pmn_casuale.so"
        if not lib.is_file():
            raise FileNotFoundError(lib)
        now=datetime.now(ROME)
        remaining=int((now.replace(hour=19,minute=18,second=0,microsecond=0)-now).total_seconds())
        if remaining <= 0:
            raise RuntimeError("Raggiunto l'orario di chiusura")
        cache(refs+raw,out/"cache.tsv")
        limit=min(14400,remaining)
        m=measure(out,cmd,job_env,sample,limit,"timeout_4h" if limit==14400 else "orario")
        state["codice_uscita"]=m["uscita"]
        if m["arresto"] or m["uscita"]!=0:
            raise RuntimeError(m["arresto"] or f"Errore del programma, codice {m['uscita']}")
        results=verify_outputs(out,sample,arm,m)
        json_file(out/"verifica_uscite.json",results)
        state["completa"]=True
    except Exception as exc:
        state["errore"]=f"{type(exc).__name__}: {exc}"
        (out/"errore.log").write_text(traceback.format_exc())
    finally:
        state["fine"]=datetime.now(ROME).isoformat()
        json_file(out/"esito.json",state)
        print(json.dumps(state),flush=True)
    return 0 if state["completa"] else 1


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("id")
    ap.add_argument("campione",choices=HOSTS)
    ap.add_argument("braccio",choices=["A","B"])
    ap.add_argument("--boot",required=True)
    ap.add_argument("--pmn-home",type=Path,required=True)
    ap.add_argument("--letture",type=Path,required=True)
    ap.add_argument("--attesi",type=Path,required=True)
    ap.add_argument("--uscite",type=Path,required=True)
    ap.add_argument("--standard",type=Path)
    ap.add_argument("--wsl",action="store_true")
    args=ap.parse_args()
    if not args.wsl and not args.standard:
        ap.error("Su Colab occorre il riferimento monolitico")
    sys.exit(main(args))
