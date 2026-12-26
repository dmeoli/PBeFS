#!/usr/bin/env python3
# mkjobs.py <old pisinger-all.csv>: the jobs of the family bnb for sched.py
# (bbseq, dimacs, taillard, pisinger), in the order of priority; the
# instances of the classes 3-5 of Pisinger that were heavy in the old runs
# (not solved, or 20 s or more, by either search) reserve 64 GB
import csv, os, sys
B = os.environ["ROOT"] + "/build/tools/"
BB = B + "BranchAndBoundBench"
heavy = set()
for r in csv.DictReader(open(sys.argv[1])):
    if r["status"] != "solved" or float(r["seconds"] or 0) >= 20:
        heavy.add((r["class"], r["n"], r["R"], int(r["id"])))
J = []
def j(name, th, gb, to, *cmd):
    J.append(f"{name} {th} {gb} {to} " + " ".join(cmd))
j("bbseq", 1, 4, 7200, B + "BranchAndBoundCounts")
G = "keller4 brock200_2 brock200_3 brock200_4 brock200_1 hamming8-4 p_hat300-1 p_hat300-2 MANN_a27 p_hat300-3".split()
for g in G:
    j(f"dm-{g}-seq", 1, 4, 43200, BB, f"--domain clique --file data-dimacs/{g}.clq --algo sequential --threads 1")
TA = "--domain flowshop --bound 2 --branch forward --incumbent opt"
j("ta-lb2f-seq", 1, 16, 86400, BB, f"{TA} --ids 1-4,6-10 --algo sequential --threads 1")
j("ta5-lb2f-dfs", 1, 4, 129600, BB, f"{TA} --ids 5 --algo sequential --select depth_first --threads 1")
for rep in range(1, 6):
    for g in G:
        j(f"dm-{g}-st16-r{rep}", 16, 4, 43200, BB, f"--domain clique --file data-dimacs/{g}.clq --algo stealing --threads 16")
    j(f"ta-lb2f-st16-r{rep}", 16, 16, 86400, BB, f"{TA} --ids 1-4,6-10 --algo stealing --threads 16")
    j(f"ta5-lb2f-st16dfs-r{rep}", 16, 4, 43200, BB, f"{TA} --ids 5 --algo stealing --select depth_first --threads 16")
F = [(c, n, R) for c in (1, 2, 3, 4, 5) for n in (50, 100, 200, 500, 1000) for R in (1000, 10000)]
def pi(c, n, R, alg, ids, name, gb):
    th = 16 if alg == "st16" else 1
    a = "stealing" if alg == "st16" else "sequential"
    j(name, th, gb, 21600, BB, f"--domain knapsack --file data-pisinger/smallcoeff/knapPI_{c}_{n}_{R}.csv --values long --ids {ids} --algo {a} --threads {th} --limit 1000000000")
for rep in range(1, 6):
    for alg in (("seq", "st16") if rep == 1 else ("st16",)):
        sfx = "" if alg == "seq" else f"-r{rep}"
        for c, n, R in F:
            if c <= 2:
                pi(c, n, R, alg, "1-100", f"pi-{c}-{n}-{R}-{alg}{sfx}", 4)
            else:
                for k in range(1, 11):
                    gb = 64 if (str(c), str(n), str(R), k) in heavy else 4
                    pi(c, n, R, alg, k, f"pi-{c}-{n}-{R}-{alg}-i{k}{sfx}", gb)
print("\n".join(J))
