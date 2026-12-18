# 8-puzzle, goal of Korf (blank in cell 0, tile t in cell t), partition 4-4
# ({1,2,3,4},{5,6,7,8}), blank minimized with the goal blank fixed: counts the
# moves (unordered) whose two ends differ by more than one in h, w/o and with
# the reflection about the main diagonal; written apart from the library
import collections, itertools
adj = [[c for c in (i-3, i+3, i-1 if i % 3 else -1, i+1 if i % 3 != 2 else -1) if 0 <= c < 9] for i in range(9)]
def table(tiles, seed_all):
    dist = {}
    goal = tuple(tiles)
    dq = collections.deque()
    starts = [b for b in range(9) if b not in goal] if seed_all else [0]
    for b in starts:
        dist[(goal, b)] = 0; dq.append((goal, b))
    while dq:
        pos, b = dq.popleft(); d = dist[(pos, b)]
        for c in adj[b]:
            if c in pos:
                i = pos.index(c); s = (pos[:i] + (b,) + pos[i+1:], c); nd = d + 1
                if dist.get(s, 99) > nd: dist[s] = nd; dq.append(s)
            else:
                s = (pos, c)
                if dist.get(s, 99) > d: dist[s] = d; dq.appendleft(s)
    h = {}
    for (pos, b), d in dist.items():
        h[pos] = min(h.get(pos, 99), d)
    return h
refl = [0, 3, 6, 1, 4, 7, 2, 5, 8]
def run(seed_all):
    part = [(1, 2, 3, 4), (5, 6, 7, 8)]
    T = [table(t, seed_all) for t in part]
    def hp(st):
        return sum(T[j][tuple(st.index(t) for t in part[j])] for j in range(2))
    def h(st, r):
        a = hp(st)
        if not r: return a
        rs = [0] * 9
        for c, t in enumerate(st): rs[refl[c]] = refl[t]
        return max(a, hp(rs))
    # reachable states from the goal
    goal = tuple(range(9)); seen = {goal}; q = collections.deque([goal])
    while q:
        u = q.popleft(); b = u.index(0)
        for c in adj[b]:
            v = list(u); v[b], v[c] = v[c], v[b]; v = tuple(v)
            if v not in seen: seen.add(v); q.append(v)
    for r in (False, True):
        bad = 0; moves = 0
        hv = {s: h(list(s), r) for s in seen}
        for u in seen:
            b = u.index(0)
            for c in adj[b]:
                v = list(u); v[b], v[c] = v[c], v[b]; v = tuple(v)
                if u < v:
                    moves += 1
                    if abs(hv[u] - hv[v]) > 1: bad += 1
        print('seed_all=%s reflect=%s moves=%d inconsistent=%d' % (seed_all, r, moves, bad))
run(True); run(False)
