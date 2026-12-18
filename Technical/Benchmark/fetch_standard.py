"""Recover the six original Bowtie 2 files directly from UniTrento's uncompressed tar.
Use a new or partially populated directory. Existing files must be exact prefixes.
Python 3.11+. Recheck all stored bytes before use. No extra copy of the tar is made.
"""
from pathlib import Path
import argparse, csv, hashlib, http.client, json, os, shutil, sys, tarfile, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
from collections import deque

PREFIX="mpa_vJan25_CHOCOPhlAnSGB_202503"
URL="https://cmprod1.cibio.unitn.it/biobakery4/metaphlan_databases/bowtie2_indexes/"+PREFIX+"_bt2.tar"
BASE=Path(__file__).resolve().parent/"reference"
MAN=json.loads((BASE/(PREFIX+"_bt2.tar.verificato.json")).read_text())
SIZE=35057633280
BLOCK=8*2**20
ROWS={r["file"]:r for r in csv.DictReader((BASE/"indici_sorgente_partizioni.tsv").read_text(encoding="utf-8-sig").splitlines(),delimiter="\t")}
def check(condition,why):
    if not condition:raise ValueError(why)
def get(a,b):
    for i in range(9):
        try:
            request=urllib.request.Request(URL,headers={"Range":f"bytes={a}-{b-1}","Accept-Encoding":"identity","User-Agent":"PMN-reference-audit/1.0"})
            with urllib.request.urlopen(request,timeout=90) as reply:
                check(reply.geturl()==URL and reply.status==206,"Unexpected endpoint or response")
                check(reply.headers.get("Content-Range")==f"bytes {a}-{b-1}/{SIZE}","Wrong byte range")
                data=reply.read(b-a+1)
                if len(data)!=b-a:raise OSError("Short response")
                return data
        except (OSError,http.client.HTTPException) as e:
            if i==8:raise
            print("Retry",i+1,"at",a,type(e).__name__,file=sys.stderr,flush=True)
            time.sleep(min(45,2**i))
def chunks(start,end,workers):
    offsets=iter(range(start,end,BLOCK))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        q=deque()
        def push():
            k=next(offsets,None)
            if k is not None:q.append(pool.submit(get,k,min(k+BLOCK,end)))
        for _ in range(workers):push()
        while q:
            data=q.popleft().result();push();yield data
def main(dest,workers):
    check(MAN["url"]==URL and MAN["byte_archivio"]==SIZE and MAN["md5_archivio"]=="75810d09663cb0fe10eb063584ed1eaa","Reference receipt differs")
    names=[PREFIX+"."+x+".bt2l" for x in ("1","2","3","4","rev.1","rev.2")]
    check(set(names)==set(MAN["sha256_file"]),"Unexpected reference manifest")
    dest.mkdir(exist_ok=True)
    check(not dest.is_symlink() and all(p.is_file() and not p.is_symlink() and p.stat().st_nlink==1 and p.name in names for p in dest.iterdir()),"Unsafe destination")
    check(shutil.disk_usage(dest).free+sum(p.stat().st_size for p in dest.iterdir())>SIZE+5*10**9,"Insufficient storage")
    offset=0;archive=hashlib.md5();t=time.monotonic();n=0;last=0
    for name in names:
        row=ROWS[name];length=int(row["byte"])
        buf=get(offset,offset+512);archive.update(buf)
        entry=tarfile.TarInfo.frombuf(buf,"utf8","strict")
        check(entry.isfile() and entry.name==name and entry.size==length,"Tar member mismatch: "+name)
        offset+=512;file=dest/name;pos=file.stat().st_size if file.exists() else 0
        check(pos<=length,"Oversized reference file")
        if pos:
            with file.open("rb") as f:
                while data:=f.read(BLOCK):archive.update(data)
        if pos<length:
            with file.open("ab" if pos else "xb") as f:
                check(f.tell()==pos,"File changed")
                for buf in chunks(offset+pos,offset+length,workers):
                    check(f.write(buf)==len(buf),"Incomplete write")
                    archive.update(buf);n+=len(buf)
                    if n-last>=256*2**20:
                        last=n
                        print(f"{offset+f.tell():,}/{SIZE:,} bytes, {n/1e6/(time.monotonic()-t):.2f} MB/s",flush=True)
        dig=hashlib.sha256();md=hashlib.md5()
        with file.open("rb") as f:
            while data:=f.read(BLOCK):dig.update(data);md.update(data)
        check(file.stat().st_size==length and dig.hexdigest()==MAN["sha256_file"][name] and md.hexdigest()==row["md5_osservato"]==row["md5_atteso_provenienza"],"Digest mismatch: "+name)
        print(name,length,dig.hexdigest(),flush=True)
        offset+=length;next_header=(offset+511)//512*512
        if next_header>offset:archive.update(get(offset,next_header))
        offset=next_header
    check(1024<=SIZE-offset<=10240,"Unexpected archive tail")
    tail=get(offset,SIZE);archive.update(tail)
    check(not any(tail) and archive.hexdigest()==MAN["md5_archivio"],"Archive MD5 mismatch")
    print("Complete tar MD5 and six stored SHA-256 and MD5 values verified.",archive.hexdigest(),flush=True)
if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dest",type=Path)
    parser.add_argument("--workers",type=int,default=2,choices=[1,2,3,4])
    args=parser.parse_args()
    main(args.dest,args.workers)

