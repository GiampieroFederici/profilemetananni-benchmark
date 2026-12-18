"""Collaudo Linux esclusivamente tecnico di cronometro, cache e arresto dei discendenti."""
import json
import os
import subprocess
import sys
from pathlib import Path
from misura_fase2 import measure
from prevolo import cache, io_probe, json_file

child = """
import os, subprocess, sys, time
from pathlib import Path
s='control'
print('PMN_STADIO\\tpulizia',flush=True)
time.sleep(.25)
print('PMN_STADIO\\tmetaphlan',flush=True)
with Path('pmn_work/metaphlan/control_profile.txt').open('w') as f:
    f.write('a'); f.flush(); time.sleep(.45)
print('PMN_STADIO\\tkraken',flush=True)
with Path('pmn_work/kraken/control.bracken').open('w') as f:
    f.write('b'); f.flush(); time.sleep(.50)
print('PMN_STADIO\\tfine_profili',flush=True)
time.sleep(.30)
"""
long_job="""
import os, subprocess, sys, time
from pathlib import Path
p=subprocess.Popen([sys.executable,'-c','import time; time.sleep(120)'], start_new_session=True)
Path('pid_nipote.txt').write_text(str(p.pid))
time.sleep(120)
"""

if __name__=="__main__":
    root=Path(sys.argv[1]).resolve()
    root.mkdir(exist_ok=False,parents=True)
    a=root/"successo"; a.mkdir()
    probe=root/"lettura_IO.bin"
    baseline=io_probe(probe)
    cache([probe],root/"cache.tsv")
    success=measure(a,[sys.executable,"-c",child],os.environ.copy(),"control",20,"timeout_collaudo")
    d=success["secondi_per_motore"]
    assert success["uscita"]==0 and success["arresto"] is None and success["campioni_PSS_validi"]>0
    assert d["metaphlan"]>=0.40 and d["kraken"]>=0.44 and success["dopo_due_tabelle_s"]>=0.24
    b=root/"arresto"; b.mkdir()
    stop=measure(b,[sys.executable,"-c",long_job],os.environ.copy(),"control",2,"timeout_collaudo")
    pid=int((b/"pid_nipote.txt").read_text())
    assert stop["arresto"]=="timeout_collaudo" and stop["uscita"]!=0 and not Path(f"/proc/{pid}").exists()
    result=dict(successo=True,cache=baseline,profilo_tecnico_s=d,ritardo_report_s=success["dopo_due_tabelle_s"],
                PSS_osservata=success["picco_PSS_campionato_KiB"],arresto=stop["uscita"],nipote_residuo=False)
    json_file(root/"collaudo.json",result)
    print(json.dumps(result),flush=True)
