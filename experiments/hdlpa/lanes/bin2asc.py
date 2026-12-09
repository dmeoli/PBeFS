# DIMACS binary clique format (.b) to ASCII: a first line with the length of
# the preamble, the preamble ("c" lines and "p col n m"), then row i of the
# lower triangle (j <= i) in ceil((i+1)/8) bytes, most significant bit first
import sys
data = open(sys.argv[1], 'rb').read()
nl = data.index(b'\n')
plen = int(data[:nl])
pre = data[nl + 1: nl + 1 + plen].decode()
n = m = None
for line in pre.splitlines():
    if line.startswith('p '):
        f = line.split(); n, m = int(f[2]), int(f[3])
pos = nl + 1 + plen
edges = []
for i in range(n):
    k = (i + 1 + 7) // 8
    row = data[pos:pos + k]; pos += k
    for j in range(i + 1):
        if row[j // 8] & (0x80 >> (j % 8)):
            edges.append((i + 1, j + 1))
assert pos == len(data), (pos, len(data))
assert len(edges) == m, (len(edges), m)
out = [l for l in pre.splitlines() if l.startswith('c ')]
out.append('p edge %d %d' % (n, m))
out += ['e %d %d' % e for e in edges]
print('\n'.join(out))
