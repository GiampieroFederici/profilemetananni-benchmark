"""Fetch one ENA pair into a new directory and verify size, MD5 and SHA-256. No automatic download."""
import argparse,csv,hashlib,os,shutil,sys
from pathlib import Path
from urllib.request import urlopen,build_opener,HTTPRedirectHandler
from urllib.parse import urlsplit

class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self,*args,**kwargs):return None

def get(rows,out):
    if {r["mate"] for r in rows}!={"1","2"} or len(rows)!=2:raise ValueError("Mate count")
    out.mkdir(parents=True,exist_ok=False)
    opener=build_opener(NoRedirect)
    for row in rows:
        url=row["URL"]
        expected=int(row["bytes"])
        name=row["accession"]+"_"+row["mate"]+".fastq.gz"
        u=urlsplit(url)
        if u.scheme!="https" or u.netloc!="ftp.sra.ebi.ac.uk" or not u.path.startswith("/vol1/fastq/") or u.query or u.fragment or not u.path.endswith("/"+name) or name!=row["filename"] or Path(name).name!=name:
            raise ValueError("Unexpected ENA address")
        temp=out/(name+".part")
        md5,sha=hashlib.md5(),hashlib.sha256()
        with opener.open(url,timeout=180) as src,temp.open("xb") as dst:
            while block:=src.read(2**20):
                if dst.tell()+len(block)>expected:raise ValueError("Excess bytes for "+name)
                dst.write(block);md5.update(block);sha.update(block)
        if (temp.stat().st_size,md5.hexdigest(),sha.hexdigest())!=(expected,row["ENA_MD5"],row["observed_SHA256"]):
            raise ValueError("Checksum mismatch for "+name)
        if os.name=="nt":
            temp.rename(out/name)  # Windows refuses an existing destination
        else:
            os.link(temp,out/name)
            temp.unlink()
        print(name,sha.hexdigest())

if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("accession",choices=("SRR4875279","SRR4875292","ERR4757815","ERR4757841","ERR2984773"))
    a.add_argument("out",type=Path)
    args=a.parse_args()
    with (Path(__file__).resolve().parent/"reference/ena_reads.tsv").open(encoding="utf-8") as f:
        rows=[r for r in csv.DictReader(f,delimiter="\t") if r["accession"]==args.accession]
    get(rows,args.out)
