"""Read a systemd service cgroup from outside it. Start before the service. Linux cgroup v2."""
import argparse,csv,re,time
from pathlib import Path

def monitor(unit,destination):
    if not re.fullmatch(r"pmn-replay-[a-z0-9-]{1,60}",unit):raise ValueError("Invalid unit name")
    group=Path("/sys/fs/cgroup/system.slice")/(unit+".service")
    deadline=time.monotonic()+180
    seen=False
    with destination.open("x",buffering=1) as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(["monotono_s","memory_current","memory_peak","memory_swap_peak","anon","file","oom","oom_kill","oom_kill_vm"])
        while True:
            try:
                get=lambda n:(group/n).read_text().strip()
                mem=dict(x.split() for x in get("memory.stat").splitlines())
                events=dict(x.split() for x in get("memory.events").splitlines())
                vm=dict(x.split() for x in Path("/proc/vmstat").read_text().splitlines())
                w.writerow([time.monotonic(),get("memory.current"),get("memory.peak"),get("memory.swap.peak"),
                            mem["anon"],mem["file"],events["oom"],events["oom_kill"],vm["oom_kill"]])
                seen=True
            except FileNotFoundError:
                if seen:break
                if time.monotonic()>=deadline:raise TimeoutError("Service not observed within 180 s")
            time.sleep(1)
if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("unit")
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    monitor(args.unit,args.output)
