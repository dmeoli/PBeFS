# inclusive Ir of the calls from functions matching argv[2] to functions
# matching argv[3]
import re, sys
names = {}
def name(tok):
    m = re.match(r"\((\d+)\)(?: (.*))?", tok)
    if not m: return tok
    if m.group(2): names[m.group(1)] = m.group(2)
    return names[m.group(1)]
fn = cfn = None; pending = False; tot = 0; n = 0
for line in open(sys.argv[1]):
    line = line.rstrip("\n")
    if line.startswith("fn="): fn = name(line[3:]); continue
    if line.startswith("cfn="): cfn = name(line[4:]); continue
    if line.startswith("calls="): pending = int(line[6:].split()[0]); continue
    if pending is not False and line and (line[0].isdigit() or line[0] in "+-*"):
        if re.search(sys.argv[2], fn) and re.search(sys.argv[3], cfn):
            tot += int(line.split()[1]); n += pending
        pending = False
print(tot, n)
