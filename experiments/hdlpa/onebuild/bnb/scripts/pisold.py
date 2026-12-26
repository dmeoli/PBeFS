#!/usr/bin/env python3
# pisold.py <old pisinger-all.csv> <new pisinger.csv>: instance by instance,
# old against new sequential runs of Pisinger (status and evaluated nodes)
import csv, re, sys, collections
old = {}
for r in csv.DictReader(open(sys.argv[1])):
    if r["algo"] == "seq":
        old[(r["class"], r["n"], r["R"], int(r["id"]))] = (r["status"], r["expanded"])
new = {}
for r in csv.DictReader(open(sys.argv[2])):
    m = re.match(r"pi-(\d)-(\d+)-(\d+)-seq(?:-i(\d+))?$", r["run"])
    if not m or not r["instance"]:
        continue
    k = int(r["instance"].rsplit("/", 1)[1])
    new[(m.group(1), m.group(2), m.group(3), k)] = (r["status"], r["expanded"])
tr = collections.Counter(); so = collections.Counter(); sn = collections.Counter(); diff = []
for k, v in new.items():
    o = old.get(k)
    if not o:
        continue
    tr[(k[0], o[0], v[0])] += 1
    if o[0] == v[0] == "solved":
        so[k[0]] += int(o[1]); sn[k[0]] += int(v[1])
        if o[1] != v[1]:
            diff.append((k, o[1], v[1]))
for k in sorted(tr): print("class %s: old %s -> new %s: %d" % (k + (tr[k],)))
for c in sorted(so): print("class %s, solved by both: old nodes %d, new %d" % (c, so[c], sn[c]))
print("instances solved by both with different nodes:", len(diff), diff[:5])
