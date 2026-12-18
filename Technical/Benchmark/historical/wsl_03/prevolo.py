"""Controlli fuori cronometro, disco, residenza dei file e ingressi della coppia."""
import csv
import ctypes
import gzip
import hashlib
import json
import mmap
import os
import platform
import shutil
import socket
import subprocess
import time
from datetime import datetime, timezone
from decimal import Decimal
from pathlib import Path

GIB = 1024**3
INDICE = "mpa_vJan25_CHOCOPhlAnSGB_202503"
LIBC = ctypes.CDLL(None, use_errno=True)
LIBC.mincore.argtypes = [ctypes.c_void_p, ctypes.c_size_t, ctypes.POINTER(ctypes.c_ubyte)]
LIBC.mmap.argtypes = [ctypes.c_void_p, ctypes.c_size_t, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int64]
LIBC.mmap.restype = ctypes.c_void_p
LIBC.munmap.argtypes = [ctypes.c_void_p, ctypes.c_size_t]


def json_file(path, data):
    with path.open("x", encoding="utf-8") as out:
        json.dump(data, out, ensure_ascii=False, indent=2)
        out.write("\n")


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def hash_stream(src, algorithm="sha256"):
    h = hashlib.new(algorithm)
    for data in iter(lambda: src.read(4 * 1024**2), b""):
        h.update(data)
    return h.hexdigest()


def params(home):
    rows = (home / "installazione.env").read_text().splitlines()
    return {k: Path(v) for k, v in (row.split("=", 1) for row in rows if row and not row.startswith("#"))}


def pagine_residenti(f, offset, size, page):
    # La mappatura in sola lettura evita di riservare memoria privata per l'indice completo.
    addr = LIBC.mmap(None, size, mmap.PROT_READ, mmap.MAP_SHARED, f.fileno(), offset)
    if addr == ctypes.c_void_p(-1).value:
        code = ctypes.get_errno()
        raise OSError(code, f"mmap {size} byte a offset {offset}: {os.strerror(code)}", f.name)
    try:
        vector = (ctypes.c_ubyte * ((size + page - 1) // page))()
        if LIBC.mincore(addr, size, vector):
            code = ctypes.get_errno()
            raise OSError(code, f"mincore {size} byte a offset {offset}: {os.strerror(code)}", f.name)
        return sum(flag & 1 for flag in vector)
    finally:
        if LIBC.munmap(addr, size):
            code = ctypes.get_errno()
            raise OSError(code, os.strerror(code), f.name)


def resident(f):
    size = os.fstat(f.fileno()).st_size
    page = os.sysconf("SC_PAGE_SIZE")
    pages = (size + page - 1) // page
    window = 16384 * page
    used = sum(pagine_residenti(f, offset, min(window, size - offset), page)
               for offset in range(0, size, window))
    return used, pages


def cache(paths, out):
    paths = sorted(set(p.resolve(strict=True) for p in paths))
    before = {}
    for p in paths:
        with p.open("rb") as f:
            before[p] = resident(f)[0]
            os.fsync(f.fileno())
            os.posix_fadvise(f.fileno(), 0, 0, os.POSIX_FADV_DONTNEED)
    failures = []
    with out.open("x", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["file", "byte", "pagina_byte", "pagine", "residenti_prima", "residenti_dopo", "entro_soglia"])
        for p in paths:
            with p.open("rb") as stream:
                used, pages = resident(stream)
            size = p.stat().st_size
            ok = size < 1024**2 or 1000 * used <= pages
            w.writerow([p, size, os.sysconf("SC_PAGE_SIZE"), pages, before[p], used, ok])
            if not ok:
                failures.append(str(p))
    if failures:
        raise RuntimeError(f"Cache fuori soglia in {len(failures)} file: {failures[:3]}")


def io_probe(path):
    if not path.exists():
        with path.open("xb") as f:
            for _ in range(16):
                f.write(os.urandom(1024**2))
            f.flush()
            os.fsync(f.fileno())
    with path.open("rb") as f:
        if os.fstat(f.fileno()).st_size != 16 * 1024**2:
            raise ValueError("File tecnico di I/O incompleto")
        os.fsync(f.fileno())
        os.posix_fadvise(f.fileno(), 0, 0, os.POSIX_FADV_DONTNEED)
        start = time.monotonic()
        digest = hash_stream(f)
    return dict(file=str(path), byte=path.stat().st_size, sha256=digest, secondi=time.monotonic() - start)


def ingressi(sample, inp, attesi, out):
    rows = [r for r in table(attesi / "fastq_impronte.tsv") if r["run"] == sample]
    sizes = [r for r in table(attesi / "spazio_per_campione.tsv") if r["run"] == sample]
    if len(rows) != 2 or {r["mate"] for r in rows} != {"1", "2"} or len(sizes) != 1:
        raise ValueError("Campione o mate assenti dal pannello fissato")
    sizes = sizes[0]
    paths = []
    records = []
    total = 0
    for r in sorted(rows, key=lambda x: x["mate"]):
        path = (inp / (sample + "_" + r["mate"] + ".fastq.gz")).resolve(strict=True)
        if path.name != r["file"]:
            raise ValueError(f"Nome inatteso {path}")
        md5, sha = hashlib.md5(), hashlib.sha256()
        with path.open("rb") as f:
            for block in iter(lambda: f.read(4 * 1024**2), b""):
                sha.update(block)
                md5.update(block)
        actual = path.stat().st_size
        if (actual, md5.hexdigest(), sha.hexdigest()) != (int(r["byte"]), r["md5_ENA"], r["sha256_letto"]):
            raise ValueError(f"Impronta delle letture discordante: {path.name}")
        with gzip.open(path, "rb") as gz:
            plain = sum(len(b) for b in iter(lambda: gz.read(4 * 1024**2), b""))
        records.append(dict(mate=r["mate"], file=str(path), byte=actual, md5=md5.hexdigest(),
                            sha256=sha.hexdigest(), byte_decompressi=plain))
        total += plain
        paths.append(path)
    json_file(out / "letture.json", records)
    compressed = sum(r["byte"] for r in records)
    pairs = int(sizes["coppie"])
    # Stima dei file simultanei di A: volumi compressi stimati con il FASTQ grezzo misurato.
    # Per il profilo riserviamo anche un FASTQ convertito e 128 byte per ciascuna lettura mappabile.
    host = 3 * compressed + (total + pairs * (len(str(pairs)) + 1) if sizes["filtro_due_fasi"] == "True" else 0)
    profile = compressed + total + 2 * pairs * 128
    classica = max(host, profile) + 128 * 1024**2
    pmn = int(Decimal(sizes["stima_PMN_GB_decimali"]) * 10**9)
    disk = dict(compressi_byte=compressed, decompressi_byte=total, coppie=pairs, fase_ospite_byte=host,
                fase_profilo_byte=profile, margine_report_A_byte=128 * 1024**2, stima_A_byte=classica,
                stima_PMN_byte=pmn, riserva_byte=2*GIB, soglia_byte=max(classica, pmn) + 2*GIB)
    return paths, disk


def riferimenti(cfg, standard):
    paths = []
    for host in ("sus_scrofa", "homo_sapiens", "bos_taurus"):
        ix = list((cfg["PMN_OSPITE"] / host).glob("*.bt2*"))
        if len(ix) != 6:
            raise ValueError(f"Indice ospite incompleto: {host}")
        paths.extend(ix)
    for j in range(1, 7):
        ix = list((cfg["PMN_FETTE"] / f"idx{j}").glob("*.bt2"))
        if len(ix) != 6:
            raise ValueError(f"Indice partizione incompleto: {j}")
        paths.extend(ix)
    paths.extend([cfg["PMN_FETTE"]/"fette_gruppi.tsv", cfg["PMN_MPA_DB"]/(INDICE+".pkl"),
                  cfg["PMN_MPA_DB"]/(INDICE+".ridotto.sqlite")])
    paths.extend(cfg["PMN_KRAKEN_COMPLETO"]/n for n in ("hash.k2d","opts.k2d","taxo.k2d","database150mers.kmer_distrib"))
    if standard:
        ix = list(standard.glob(INDICE+".*.bt2l"))
        if len(ix) != 6:
            raise ValueError("Indice MetaPhlAn monolitico incompleto")
        paths.extend(ix + [standard/(INDICE+".pkl")])
    return paths


def gruppo():
    line = next(r for r in Path("/proc/self/cgroup").read_text().splitlines() if r.startswith("0::"))
    root = Path("/sys/fs/cgroup")
    current = root / line[3:].lstrip("/")
    return current if (current/"memory.events").exists() else root


def group_values():
    g = gruppo()
    names = ("memory.max","memory.swap.max","memory.peak","memory.events","memory.swap.peak","cpu.max","cpu.stat")
    return {k:(g/k).read_text().strip() for k in names if (g/k).is_file()}


def machine(env, wsl):
    mem = {l.split(":")[0]: int(l.split()[1]) for l in Path("/proc/meminfo").read_text().splitlines()
           if l.startswith(("MemTotal:", "MemAvailable:", "SwapTotal:"))}
    cpus = sorted(os.sched_getaffinity(0))
    g = group_values()
    quota, period = g["cpu.max"].split()
    if len(cpus) < 4 or (quota != "max" and int(quota) < 4*int(period)) or mem["SwapTotal"] != 0:
        raise RuntimeError("CPU o swap incompatibili col protocollo")
    ram = int(subprocess.check_output(["awk",'/^MemTotal:/ {printf "%d",$2*1024}',"/proc/meminfo"]))
    size = (env["PMN_KRAKEN_COMPLETO"]/"hash.k2d").stat().st_size
    if ram != mem["MemTotal"]*1024 or size <= ram:
        raise RuntimeError("La release non assegnerebbe 16 thread a Kraken")
    zswap=Path("/sys/module/zswap/parameters/enabled")
    state = zswap.read_text().strip() if zswap.exists() else "assente"
    zram = {p.name:(p/"disksize").read_text().strip() for p in Path("/sys/block").glob("zram*")}
    if wsl and (not 7*GIB < ram <= 8*GIB or g.get("memory.max") != str(8*GIB)
                or g.get("memory.swap.max") != "0" or state not in {"N","0","assente"} or any(int(v) for v in zram.values())):
        raise RuntimeError(f"Vincoli WSL non confermati: RAM {ram}, cgroup {g}, zswap {state}, zram {zram}")
    return dict(utc=datetime.now(timezone.utc).isoformat(), nodo=socket.gethostname(),
                boot=Path("/proc/sys/kernel/random/boot_id").read_text().strip(), kernel=platform.release(),
                cpu_accessibili=cpus, affinità_corsa=cpus[:4], memoria_KiB=mem, ram_letta_PMN_byte=ram,
                hash_kraken_byte=size, cgroup=g, zswap=state, zram=zram,
                cpu_info=subprocess.check_output(["lscpu"],text=True), cpu_stat_pre=Path("/proc/stat").read_text().splitlines()[0])
