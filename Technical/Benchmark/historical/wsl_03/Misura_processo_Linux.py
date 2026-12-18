"""Cronometra un comando Linux e campiona la PSS del suo albero di processi."""
import argparse
import json
import os
import signal
import select
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

KEYS = ("Pss", "Pss_Anon", "Pss_File", "Pss_Shmem")


def processi(root):
    children = {}
    for entry in Path("/proc").iterdir():
        if entry.name.isdigit():
            try:
                fields = (entry / "stat").read_text().rsplit(")", 1)[1].split()
                children.setdefault(int(fields[1]), []).append(int(entry.name))
            except (FileNotFoundError, ProcessLookupError, PermissionError):
                continue
    tree = [root]
    for pid in tree:
        tree.extend(children.get(pid, ()))
    return tree


def memoria(root):
    total = {k: 0 for k in KEYS}
    count = 0
    for pid in processi(root):
        try:
            lines = Path(f"/proc/{pid}/smaps_rollup").read_text().splitlines()
        except (FileNotFoundError, ProcessLookupError):
            continue
        except PermissionError:
            return None
        values = {}
        for line in lines:
            name, _, value = line.partition(":")
            if name in KEYS:
                values[name] = int(value.split()[0])
        if set(values) != set(KEYS):
            return None
        for name in KEYS:
            total[name] += values[name]
        count += 1
    return (count, total) if count else None


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("cartella", type=Path, help="nuova cartella della misura")
    ap.add_argument("--limite-s", required=True, type=int)
    # Il separatore conserva integralmente le opzioni del comando misurato.
    if "--" not in sys.argv:
        ap.error("usare: --limite-s SECONDI CARTELLA -- comando argomenti")
    sep = sys.argv.index("--")
    args = ap.parse_args(sys.argv[1:sep])
    cmd = sys.argv[sep+1:]
    if not cmd or args.limite_s <= 0:
        ap.error("specificare un limite positivo e un comando")
    args.cartella.mkdir(parents=True, exist_ok=False)
    stamp = datetime.now(timezone.utc).isoformat()
    tick = time.monotonic()
    bad = 0
    measured = 0
    peak = None
    timeout = False
    with (args.cartella/"stdout.log").open("w") as out, (args.cartella/"stderr.log").open("w") as err, (args.cartella/"memoria.tsv").open("w") as trace:
        trace.write("s\tprocessi\tPSS_KiB\tPSS_anon_KiB\tPSS_file_KiB\tPSS_shmem_KiB\n")
        p = subprocess.Popen(cmd, stdout=out, stderr=err, start_new_session=True)
        descriptor = None
        try:
            descriptor = os.pidfd_open(p.pid)
            poller = select.poll()
            poller.register(descriptor, select.POLLIN)
            while True:
                pid, status, usage = os.wait4(p.pid, os.WNOHANG)
                if pid:
                    p.returncode = os.waitstatus_to_exitcode(status)
                    break
                elapsed = time.monotonic() - tick
                sample = memoria(p.pid)
                if sample:
                    n, values = sample
                    trace.write(f"{elapsed:.3f}\t{n}\t" + "\t".join(str(values[k]) for k in KEYS) + "\n")
                    trace.flush()
                    measured += 1
                    if peak is None or values["Pss"] > peak["Pss"]:
                        peak = values
                else:
                    bad += 1
                if elapsed >= args.limite_s:
                    timeout = True
                    try:
                        os.killpg(p.pid, signal.SIGTERM if elapsed < args.limite_s + 10 else signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                # pidfd segnala subito la fine anche fra due campionamenti successivi.
                poller.poll(max(0, round((1 - (time.monotonic() - tick - elapsed)) * 1000)))
        finally:
            if descriptor is not None:
                os.close(descriptor)
            if p.returncode is None:
                try:
                    os.killpg(p.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                p.wait()
    result = dict(inizio_utc=stamp, comando=cmd, limite_s=args.limite_s, limite_raggiunto=timeout,
                  uscita=p.returncode, tempo_reale_s=time.monotonic()-tick,
                  cpu_utente_s=usage.ru_utime, cpu_sistema_s=usage.ru_stime, maxrss_KiB=usage.ru_maxrss,
                  picco_PSS_campionato_KiB=peak, periodo_campionamento_s=1,
                  campioni_PSS_validi=measured, campioni_PSS_non_disponibili=bad)
    (args.cartella/"misura.json").write_text(json.dumps(result,indent=2)+"\n")
    return 124 if timeout else (p.returncode if p.returncode >= 0 else 128-p.returncode)


if __name__ == "__main__":
    raise SystemExit(main())
