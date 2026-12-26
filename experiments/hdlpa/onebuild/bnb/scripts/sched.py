#!/usr/bin/env python3
# sched.py <jobs file>: runs the lines "name threads memGB timeout_s cmd..."
# of the jobs file through run1.sh (family bnb), from $ROOT/bnb-data,
# within 16 threads for the jobs with more than one thread, 8 for the
# single-threaded ones, and 100 GB of reserved memory in all; a job above
# 8 GB starts only if node 1 has its memory plus 40 GB free. The file is
# re-read at every pass, so jobs can be appended; a job runs once
# (runs/bnb/<name>.started); each command runs under /usr/bin/time for the
# peak RSS; a job with more than one thread that waits only for memory
# stops new single-threaded jobs until it starts. Stops when every job has run and the file holds the line STOP.
import os, re, subprocess, sys, time
H = os.environ["ROOT"]
R = H + "/runs/bnb"
W = H + "/bnb-data"
os.makedirs(R, exist_ok=True)
def node1free():
    out = subprocess.run(["numactl", "-H"], capture_output=True, text=True).stdout
    return int(re.search(r"node 1 free: (\d+) MB", out).group(1)) // 1024
run = {}
while True:
    jobs = []
    stop = False
    for line in open(sys.argv[1]):
        f = line.split()
        if not f or f[0].startswith("#"):
            continue
        if f[0] == "STOP":
            stop = True
            continue
        jobs.append((f[0], int(f[1]), int(f[2]), int(f[3]), f[4:]))
    for n, p in list(run.items()):
        if p[0] is not None and p[0].poll() is not None:
            del run[n]
    done = {l.split(",")[0] for l in open(f"{R}/runs.log")} if os.path.exists(f"{R}/runs.log") else set()
    for n, th, gb, to, cmd in jobs:      # started by an earlier scheduler
        if n not in run and n not in done and os.path.exists(f"{R}/{n}.started"):
            run[n] = (None, th, gb)
    for n in [n for n in run if run[n][0] is None and n in done]:
        del run[n]
    tm = sum(p[1] for p in run.values() if p[1] > 1)
    ts = sum(p[1] for p in run.values() if p[1] == 1)
    mem = sum(p[2] for p in run.values())
    pending = 0
    hold = False          # a multi-threaded job waits for memory: no new single-threaded job
    for n, th, gb, to, cmd in jobs:
        if os.path.exists(f"{R}/{n}.started"):
            continue
        pending += 1
        if th > 1 and tm + th > 16:
            continue
        if th == 1 and (ts + 1 > 8 or hold):
            continue
        if mem + gb > 100:
            if th > 1:
                hold = True
            continue
        if gb > 8 and node1free() < gb + 40:
            continue
        open(f"{R}/{n}.started", "w").write(time.strftime("%FT%TZ", time.gmtime()) + "\n")
        vm = 64000000 if gb > 16 or cmd[0].endswith("BranchAndBoundBench") else 16000000
        c = [H + "/run1.sh", "bnb", n, str(to), str(vm),
             "/usr/bin/time", "-f", "maxrss_kB %M"] + cmd
        run[n] = (subprocess.Popen(c, cwd=W, stdin=subprocess.DEVNULL,
                                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL), th, gb)
        if th > 1: tm += th
        else: ts += 1
        mem += gb
    if stop and pending == 0 and not run:
        break
    time.sleep(5)
print("SCHED-DONE", time.strftime("%FT%TZ", time.gmtime()))
