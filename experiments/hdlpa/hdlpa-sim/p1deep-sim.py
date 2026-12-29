"""One-worker HD-LPA* with the deep ties (rule of HDLPAStar.h with p = 1):
least() takes the top of U by the queue key (lpa_queue_key) if eligible
(lpa_eligible), else least_goal() takes an inconsistent goal of
min(g, rhs) <= B; B = min over the goals of min(g, rhs) (mirror exact with
one worker). Checks, per episode: each state at most once under, at most
once over, nothing after an over expansion; final B = Dijkstra; (Rhs)."""
import random, heapq, sys

INF = float('inf')
NMAX = 9
COV = {'goalrule':0,'goalrule_over':0,'goalrule_with_underBB':0,'under':0,'exp':0,'twice':0}


def run(seed, ties='deep', variant=None):
    R = random.Random(seed)
    n = R.randint(3, NMAX)
    arcs = {}
    for u in range(n):
        for v in range(n):
            if u != v and R.random() < 0.35:
                arcs[(u, v)] = R.randint(1, 3)
    s0 = 0
    allgoals = R.sample(range(1, n), min(n - 1, R.randint(1, 3)))
    base = dict(arcs)
    # h: (scaled) distance to the union of all goals under the base costs,
    # which lower-bound all costs of all episodes -> consistent, h = 0 on goals
    rev = {}
    for (u, v), c in base.items():
        rev.setdefault(v, []).append((u, c))
    dmin = {v: INF for v in range(n)}
    pq = [(0, t) for t in allgoals]
    for t in allgoals:
        dmin[t] = 0
    while pq:
        d, v = heapq.heappop(pq)
        if d > dmin[v]:
            continue
        for u, c in rev.get(v, []):
            if d + c < dmin[u]:
                dmin[u] = d + c
                heapq.heappush(pq, (d + c, u))
    hk = R.choice(['exact', 'half', 'zero'])
    km = R.choice([0, 0, R.randint(0, 5)])

    def h(v):
        d = dmin[v]
        if d == INF:
            d = 0  # unreachable from goals: 0 is consistent? use 0 only if safe
        return {'exact': d, 'half': d // 2, 'zero': 0}[hk]
    # dmin infinite for states not reaching any goal; h must stay consistent:
    # for u with dmin = inf and arc u->v, h(u)=0 <= c + h(v): ok; for v with
    # dmin inf and u->v with dmin(u) finite: dmin(u) <= c + dmin(v) = inf? no:
    # dmin(u) finite never comes through v, and h(u) <= c + 0 may fail.
    # So check consistency and fall back to h = 0 if violated.
    cost = dict(arcs)

    def consistent():
        for (u, v), c in cost.items():
            if c < INF and h(u) > c + h(v):
                return False
        return all(h(t) == 0 for t in allgoals)
    if not consistent():
        hk = 'zero'

    goals = set(R.sample(allgoals, R.randint(1, len(allgoals))))
    g = {}; rhs = {}; par = {}

    def G(v): return g.get(v, INF)
    def RHS(v): return rhs.get(v, INF)

    def preds(v): return [(u, c) for (u, w), c in cost.items() if w == v and c < INF]
    def succs(u): return [(w, c) for (x, w), c in cost.items() if x == u and c < INF]

    def rescan(v):
        if v == s0:
            rhs[v] = 0; par[v] = None; return
        best, bp = INF, None
        for w, c in preds(v):
            x = G(w) + c
            if x < best:
                best, bp = x, w
        rhs[v] = best; par[v] = bp

    def B():
        return min([min(G(t), RHS(t)) for t in goals] + [INF])

    def key(v):
        m = min(G(v), RHS(v))
        return (m + h(v) + km, m)

    def over(v): return G(v) > RHS(v)

    def qkey(v):
        k = key(v)
        if ties == 'deep' and over(v):
            if variant == 'over_first':
                return (k[0], -(10**9) + (2 * k[0] - k[1] + 1))
            return (k[0], 2 * k[0] - k[1] + 1)
        return k

    def eligible(v, b):
        k = key(v); kt = (b + km, b)
        if ties == 'deep' and over(v):
            return k[0] < kt[0]
        return k < kt

    def inconsistent():
        return [v for v in set(g) | set(rhs) if G(v) != RHS(v)]

    def search(log):
        steps = 0
        while True:
            steps += 1
            if steps > 10000:
                return 'loop'
            U = inconsistent()
            b = B()
            u = None
            if U:
                qm = min(qkey(v) for v in U)
                tops = [v for v in U if qkey(v) == qm]
                top = R.choice(tops)
                if eligible(top, b):
                    u = top
            if u is None:
                cand = [t for t in goals if G(t) != RHS(t) and min(G(t), RHS(t)) <= b]
                if cand:
                    u = R.choice(cand)
                    COV['goalrule'] += 1
                    if over(u):
                        COV['goalrule_over'] += 1
                        if any((not over(v)) and key(v)[1] == b for v in U if v != u):
                            COV['goalrule_with_underBB'] += 1
            if u is None:
                return 'ok'
            COV['exp'] += 1
            if any(x[0] == u for x in log): COV['twice'] += 1
            if over(u):
                log.append((u, 'o', key(u)))
                g[u] = rhs[u]
                for w, c in succs(u):
                    if w == s0:
                        continue
                    if g[u] + c < RHS(w):
                        rhs[w] = g[u] + c; par[w] = u
            else:
                COV['under'] += 1
                log.append((u, 'u', key(u)))
                g[u] = INF
                for w, c in succs(u):
                    if w == s0:
                        continue
                    if w in rhs and par.get(w) == u:
                        rescan(w)
                rescan(u)

    def check(log, ep):
        seen = {}
        for (u, t, k) in log:
            s = seen.setdefault(u, [])
            if 'o' in s:
                return f'ep{ep}: {u} expanded after over: {s + [t]}'
            if t == 'u' and 'u' in s:
                return f'ep{ep}: {u} under twice'
            s.append(t)
        # Rhs
        for v in set(g) | set(rhs) | set(range(n)):
            if v == s0:
                if RHS(v) != 0: return 'rhs s0'
                continue
            m = min([G(w) + c for w, c in preds(v)] + [INF])
            if m != RHS(v):
                return f'ep{ep}: Rhs fails at {v}'
        # Dijkstra
        dist = {s0: 0}; pq = [(0, s0)]
        while pq:
            d, v = heapq.heappop(pq)
            if d > dist[v]: continue
            for w, c in succs(v):
                if d + c < dist.get(w, INF):
                    dist[w] = d + c; heapq.heappush(pq, (d + c, w))
        opt = min([dist.get(t, INF) for t in goals] + [INF])
        if B() != opt:
            return f'ep{ep}: B={B()} opt={opt}'
        if opt < INF:
            if min(G(t) for t in goals) != opt:
                return f'ep{ep}: least g of goals'
        return None

    rhs[s0] = 0; par[s0] = None
    stats = [0, 0]
    for ep in range(8):
        if ep > 0:
            # a batch of changes, applied by the rule of Lemma barrier
            for _ in range(R.randint(1, 4)):
                r = R.random()
                if r < 0.75 and base:
                    (u, v) = R.choice(list(base))
                    a = cost[(u, v)]
                    a2 = R.choice([INF, base[(u, v)], base[(u, v)] + R.randint(0, 4)])
                    if a2 == a:
                        continue
                    cost[(u, v)] = a2
                    if v == s0:
                        continue
                    if a2 < a:
                        if G(u) + a2 < RHS(v):
                            rhs[v] = G(u) + a2; par[v] = u
                    elif par.get(v) == u and v in rhs:
                        rescan(v)
                else:
                    t = R.choice(allgoals)
                    if t in goals and len(goals) > 1:
                        goals.discard(t)
                    else:
                        goals.add(t)
        log = []
        res = search(log)
        if res == 'loop':
            return f'loop at ep{ep}'
        stats[0] += len(log); stats[1] += sum(1 for x in log if x[1] == 'u')
        e = check(log, ep)
        if e:
            return e + f' log={log}'
    return None


if __name__ == '__main__':
    ties = sys.argv[1]; variant = sys.argv[2] if len(sys.argv) > 2 and sys.argv[2] != '-' else None
    N = int(sys.argv[3]) if len(sys.argv) > 3 else 20000
    NMAX = int(sys.argv[4]) if len(sys.argv) > 4 else 9
    bad = 0
    for s in range(N):
        e = run(s, ties, variant)
        if e:
            bad += 1
            if bad <= 3:
                print('seed', s, e[:600])
    print(ties, variant, 'failures', bad, 'of', N, COV)
