# independent check of the 15-puzzle additive PDBs with the blank "minimized":
# 0-1 BFS over (positions of the pattern tiles, blank), a move of the blank
# into a pattern tile costs 1, into another cell 0; h = min over the blank
import sys, random, collections, array
W = 4; N = 16
adj = [[c for c in (i-4, i+4, i-1 if i % 4 else -1, i+1 if i % 4 != 3 else -1) if 0 <= c < 16] for i in range(16)]
def build(tiles):
    k = len(tiles)
    def enc(pos, b):
        x = b
        for p in pos: x = x * 16 + p
        return x
    size = 16 ** (k + 1)
    dist = bytearray([255]) * size
    goal = tuple(tiles)  # tile t at cell t (goal 0 1 ... 15, blank at 0)
    s = enc(goal, 0); dist[s] = 0
    dq = collections.deque([(goal, 0)])
    while dq:
        pos, b = dq.popleft(); d = dist[enc(pos, b)]
        for c in adj[b]:
            if c in pos:
                i = pos.index(c); npos = pos[:i] + (b,) + pos[i+1:]; nd = d + 1
                e = enc(npos, c)
                if dist[e] > nd: dist[e] = nd; dq.append((npos, c))
            else:
                e = enc(pos, c)
                if dist[e] > d: dist[e] = d; dq.appendleft((pos, c))
    h = {}
    return dist, enc
part = {'555': [(1,2,4,5,8),(3,6,7,10,11),(9,12,13,14,15)]}[sys.argv[1]]
tabs = [build(t) for t in part]
refl = [0,4,8,12,1,5,9,13,2,6,10,14,3,7,11,15]
def hpart(state, tiles, tab):
    dist, enc = tab
    pos = tuple(state.index(t) for t in tiles)
    return min(dist[enc(pos, b)] for b in range(16) if b not in pos)
def h(state):
    a = sum(hpart(state, t, tb) for t, tb in zip(part, tabs))
    # reflection: tile t at cell c -> tile refl[t] at cell refl[c]
    rs = [0] * 16
    for c, t in enumerate(state): rs[refl[c]] = refl[t]
    b = sum(hpart(rs, t, tb) for t, tb in zip(part, tabs))
    return max(a, b), a
def solvable(st):
    inv = sum(1 for i in range(16) for j in range(i+1, 16) if st[i] and st[j] and st[i] > st[j])
    row = st.index(0) // 4
    return (inv + row) % 2 == 0
random.seed(1); tot = 0; tota = 0; n = int(sys.argv[2])
for _ in range(n):
    while True:
        st = list(range(16)); random.shuffle(st)
        if solvable(st): break
    m, a = h(st); tot += m; tota += a
print('mean max(h,h_refl) %.4f  mean h %.4f over %d' % (tot / n, tota / n, n))
