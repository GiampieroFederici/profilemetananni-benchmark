"""Extract verified database members from two local official vJan25 archives into a new directory."""
from pathlib import Path
import argparse,hashlib,json,tarfile,shutil
HERE=Path(__file__).resolve().parent
INDEX="mpa_vJan25_CHOCOPhlAnSGB_202503"

def extract(src,out):
    out.mkdir(parents=True,exist_ok=False)
    for suffix in ("_bt2.tar",".tar"):
        name=INDEX+suffix
        path=src/name
        manifest=json.loads((HERE/"reference"/(name+".verificato.json")).read_text())
        if path.stat().st_size!=manifest["byte_archivio"]:raise ValueError("Archive size mismatch: "+name)
        with path.open("rb") as f:
            if hashlib.file_digest(f,"md5").hexdigest()!=manifest["md5_archivio"]:raise ValueError("Archive MD5 mismatch: "+name)
        seen=set()
        with tarfile.open(path,"r:") as tar:
            for member in tar:
                n=member.name
                if not member.isfile() or n not in manifest["sha256_file"] or n in seen or n!=Path(n).name or not n.startswith(INDEX):
                    raise ValueError("Invalid database member: "+n)
                seen.add(n)
                with tar.extractfile(member) as inp,(out/n).open("xb") as dst:
                    shutil.copyfileobj(inp,dst,length=2**22)
                with (out/n).open("rb") as f:
                    if hashlib.file_digest(f,"sha256").hexdigest()!=manifest["sha256_file"][n]:
                        raise ValueError("Member SHA-256 mismatch: "+n)
                print("Verified",n,flush=True)
        if seen!=set(manifest["sha256_file"]):raise ValueError("Missing member in "+name)

if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("archives",type=Path)
    a.add_argument("out",type=Path)
    args=a.parse_args()
    extract(args.archives,args.out)
