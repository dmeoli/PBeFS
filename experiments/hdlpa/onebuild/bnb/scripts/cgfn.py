# inclusive Ir and number of calls of the functions whose name matches a pattern,
# summed over the threads, from a callgrind output file
import re, sys
from collections import defaultdict
names = {}
def name(tok):
    m = re.match(r"\((\d+)\)(?: (.*))?", tok)
    if not m: return tok
    if m.group(2): names[m.group(1)] = m.group(2)
    return names[m.group(1)]
pats = sys.argv[2:]
incl = defaultdict(int); calls = defaultdict(int)
fn = None; pending = None
for line in open(sys.argv[1]):
    line = line.rstrip("\n")
    if line.startswith("fn="): fn = name(line[3:]); continue
    if line.startswith("cfn="): cfn = name(line[4:]); continue
    if line.startswith("calls="):
        pending = (cfn, int(line[6:].split()[0])); continue
    if line and (line[0].isdigit() or line[0] in "+-*"):
        parts = line.split()
        if len(parts) < 2: continue
        c = int(parts[1])
        if pending:
            tgt, n = pending; pending = None
            calls[tgt] += n
            if tgt != fn: incl[fn] += c
        else:
            incl[fn] += c
for p in pats:
    I = sum(v for k, v in incl.items() if re.search(p, k))
    C = sum(v for k, v in calls.items() if re.search(p, k))
    print(p, I, C, I / C if C else 0)
