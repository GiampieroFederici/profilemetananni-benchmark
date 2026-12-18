"""Misure Linux del processo e dei figli, inclusi quelli che creano una nuova sessione."""
import ctypes
import errno
import json
import os
import selectors
import shutil
import signal
import struct
import subprocess
import time
from pathlib import Path

from Misura_processo_Linux import KEYS, memoria, processi
from prevolo import LIBC, GIB, group_values, json_file


def stop_figli(sig):
    # Un figlio di PMN apre una propria sessione. I pidfd evitano il riuso dei PID.
    for pid in reversed(processi(os.getpid())[1:]):
        try:
            fd = os.pidfd_open(pid)
            try:
                signal.pidfd_send_signal(fd, sig)
            finally:
                os.close(fd)
        except ProcessLookupError:
            pass


def process_details(root, seen, out, elapsed):
    for pid in processi(root):
        path = Path("/proc")/str(pid)
        try:
            raw = (path/"cmdline").read_bytes()
            if not raw or (pid, raw) in seen:
                continue
            seen.add((pid, raw))
            argv = [os.fsdecode(x) for x in raw.rstrip(b"\0").split(b"\0")]
            comm = (path/"comm").read_text().strip()
            affinity = sorted(os.sched_getaffinity(pid))
            preload = None
            if any(k in comm.lower() for k in ("kraken","classify","k2")):
                preload = any("pmn_casuale.so" in line for line in (path/"maps").read_text().splitlines())
            print(json.dumps(dict(s=elapsed,pid=pid,comm=comm,cpu=affinity,argv=argv,
                                  libreria_pmn_mappata=preload)),file=out,flush=True)
        except (ProcessLookupError,FileNotFoundError,PermissionError):
            continue


def measure(out, cmd, env, sample, limit, cause_limit):
    # Fa tornare qui gli eventuali nipoti orfani, anche se hanno cambiato gruppo di processi.
    if LIBC.prctl(36, 1, 0, 0, 0):
        raise OSError(ctypes.get_errno(), "prctl CHILD_SUBREAPER")
    group_before = group_values()
    files = {"metaphlan":("metaphlan",sample+"_profile.txt"), "kraken":("kraken",sample+".bracken")}
    watch = LIBC.inotify_init1(os.O_NONBLOCK|os.O_CLOEXEC)
    if watch < 0:
        raise OSError(ctypes.get_errno(), "inotify_init1")
    watches = {}
    for stage, (folder, filename) in files.items():
        path = out/"pmn_work"/folder
        path.mkdir(parents=True, exist_ok=True)
        wd = LIBC.inotify_add_watch(watch, os.fsencode(path), 0x8|0x80)  # CLOSE_WRITE e MOVED_TO
        if wd < 0:
            os.close(watch)
            raise OSError(ctypes.get_errno(), str(path))
        watches[wd] = (stage, filename)
    starts, ends, seen = {}, {}, set()
    peak = peak_core = None
    valid = missing = 0
    minimum = shutil.disk_usage(out).free
    status = usage = why = None
    stop_time = None
    max_lag = 0.0
    partial_line = b""
    with (out/"stdout.log").open("xb") as stdout, (out/"stderr.log").open("xb") as stderr, \
         (out/"memoria.tsv").open("x") as trace, (out/"processi.jsonl").open("x") as processes, \
         (out/"eventi_cronometro.jsonl").open("x") as events, selectors.DefaultSelector() as sel:
        def emit(ev, stage, now):
            print(json.dumps({"evento":ev, "fase":stage, "monotono_s":now}),file=events,flush=True)

        def parse_line(line, now):
            if line.startswith(b"PMN_STADIO\t"):
                name = line.partition(b"\t")[2].decode().strip()
            elif line.startswith(b"{"):
                d = json.loads(line)
                name = d.get("passo") if d.get("tipo") == "avanzamento" else None
            else:
                return
            if name and name not in starts:
                starts[name] = now
                emit("inizio", name, now)

        trace.write("s\tprocessi\tPSS_KiB\tPSS_anon_KiB\tPSS_file_KiB\tPSS_shmem_KiB\tlibero_byte\n")
        tick = time.monotonic()
        p = subprocess.Popen(cmd, cwd=out, env=env, stdout=subprocess.PIPE, stderr=stderr, start_new_session=True)
        pidfd = os.pidfd_open(p.pid)
        os.set_blocking(p.stdout.fileno(), False)
        sel.register(p.stdout,selectors.EVENT_READ,"log")
        sel.register(watch,selectors.EVENT_READ,"file")
        sel.register(pidfd,selectors.EVENT_READ,"exit")
        next_sample = tick
        try:
            while status is None:
                for key, _ in sel.select(max(0, next_sample-time.monotonic())):
                    now = time.monotonic()
                    if key.data == "log":
                        data = os.read(p.stdout.fileno(),1024*1024)
                        if not data:
                            sel.unregister(p.stdout)
                            continue
                        stdout.write(data)
                        stdout.flush()
                        *lines, partial_line = (partial_line+data).split(b"\n")
                        for line in lines:
                            parse_line(line, now)
                    elif key.data == "file":
                        buf = os.read(watch,65536)
                        pos = 0
                        while pos < len(buf):
                            wd, mask, _, size = struct.unpack_from("iIII",buf,pos)
                            name = os.fsdecode(buf[pos+16:pos+16+size].split(b"\0",1)[0])
                            pos += 16+size
                            if mask & 0x4000:
                                raise RuntimeError("Coda eventi del filesystem satura")
                            if wd in watches and name == watches[wd][1]:
                                stage = watches[wd][0]
                                ends[stage] = now
                                emit("chiusura_tabella",stage,now)
                    else:
                        _, status, usage = os.wait4(p.pid,0)
                        p.returncode = os.waitstatus_to_exitcode(status)
                now = time.monotonic()
                if status is not None:
                    break
                if now >= next_sample:
                    max_lag = max(max_lag,now-next_sample)
                    sample_mem = memoria(p.pid)
                    free = shutil.disk_usage(out).free
                    minimum = min(minimum,free)
                    if sample_mem:
                        n, values = sample_mem
                        print(f"{now-tick:.6f}",n,*(values[k] for k in KEYS),free,sep="\t",file=trace,flush=True)
                        if peak is None or values["Pss"] > peak["Pss"]:
                            peak = values
                        if "pulizia" in starts and len(ends) < 2 and (peak_core is None or values["Pss"] > peak_core["Pss"]):
                            peak_core = values
                        valid += 1
                    else:
                        missing += 1
                        print(f"{now-tick:.6f}",*(["NA"]*5),free,sep="\t",file=trace,flush=True)
                    process_details(p.pid, seen, processes, now-tick)
                    if why is None:
                        if free <= 2*GIB:
                            why = "riserva_disco"
                        elif now-tick >= limit:
                            why = cause_limit
                        elif (out/"FERMA").exists():
                            why = "arresto_richiesto"
                        if why:
                            stop_time = now
                            emit("arresto",why,now)
                    if why:
                        stop_figli(signal.SIGTERM if now-stop_time < 8 else signal.SIGKILL)
                    next_sample += 1
                    if next_sample < now:
                        next_sample = now+1
            # L'ultimo evento stdout può diventare leggibile insieme alla notifica di uscita.
            for block in iter(lambda: p.stdout.read(1024*1024) or b"", b""):
                stdout.write(block)
                *lines, partial_line = (partial_line+block).split(b"\n")
                for line in lines:
                    parse_line(line,time.monotonic())
        finally:
            os.close(pidfd)
            os.close(watch)
            p.stdout.close()
            stop_figli(signal.SIGKILL)
            if status is None:
                p.wait()
            while True:
                try:
                    os.waitpid(-1,0)
                except ChildProcessError:
                    break
        finish = time.monotonic()
    result=dict(comando=cmd,uscita=p.returncode,arresto=why,limite_s=limit,tempo_processo_s=finish-tick,
                cpu_utente_s=usage.ru_utime,cpu_sistema_s=usage.ru_stime,maxrss_processo_KiB=usage.ru_maxrss,
                picco_PSS_campionato_KiB=peak,picco_PSS_fino_ai_profili_KiB=peak_core,
                minimo_disco_libero_byte=minimum,periodo_PSS_s=1,sfasamento_massimo_campionamento_s=max_lag,
                campioni_PSS_validi=valid,campioni_PSS_mancanti=missing,monotono_avvio=tick,inizio_fasi=starts,
                chiusura_file_nativi=ends,cgroup_prima=group_before,cgroup_dopo=group_values())
    if all(k in starts and k in ends and ends[k]>=starts[k] for k in files):
        result["secondi_per_motore"] = {k:ends[k]-starts[k] for k in files}
        if "pulizia" in starts:
            result["tempo_fino_alle_due_tabelle_s"] = max(ends.values())-starts["pulizia"]
            result["avvio_prima_pulizia_s"] = starts["pulizia"]-tick
            result["dopo_due_tabelle_s"] = finish-max(ends.values())
    json_file(out/"misura.json",result)
    return result
