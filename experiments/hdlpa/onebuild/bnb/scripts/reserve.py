#!/usr/bin/env python3
# reserve.py: in jobs.txt, the memory reserved by each pending run of the
# classes 3-5 of Pisinger with 16 workers becomes 1.5 times the peak RSS of
# its sequential run (at least 4 GB, at most 64), once that run has ended
# without running out of memory
import os, re
R = os.environ["ROOT"] + "/runs/bnb"
done = {l.split(",")[0] for l in open(f"{R}/runs.log")}
out = []
for l in open("jobs.txt"):
    f = l.split(" ")
    m = re.match(r"(pi-[345]-\d+-\d+)-st16-i(\d+)-r\d", f[0])
    if m and not os.path.exists(f"{R}/{f[0]}.started"):
        s = f"{m.group(1)}-seq-i{m.group(2)}"
        if s in done and os.path.exists(f"{R}/{s}.out") and os.path.getsize(f"{R}/{s}.out") > 0:
            k = re.findall(r"maxrss_kB (\d+)", open(f"{R}/{s}.err").read())
            if k:
                f[2] = str(max(4, min(64, int(1.5 * int(k[-1]) / 1e6) + 1)))
    out.append(" ".join(f))
open("jobs.tmp", "w").write("".join(out))
os.replace("jobs.tmp", "jobs.txt")
