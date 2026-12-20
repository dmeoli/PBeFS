# A* expansions on the gridworlds of figure 8 of Koenig, Likhachev and Furcy (AIJ 2004)
# under variants of the construction: w x w cells, 4 moves, costs 1 or 2, Manhattan h
import random, heapq, sys
def world(w, sym, rng):
    cost = {}
    for y in range(w):
        for x in range(w):
            for dx, dy in ((0,-1),(-1,0),(1,0),(0,1)):
                nx, ny = x+dx, y+dy
                if 0 <= nx < w and 0 <= ny < w:
                    if sym and ((nx,ny),(x,y)) in cost: cost[((x,y),(nx,ny))] = cost[((nx,ny),(x,y))]
                    else: cost[((x,y),(nx,ny))] = rng.randint(1,2)
    return cost
def astar(w, cost, s, t, lowg):
    h = lambda v: abs(v[0]-t[0]) + abs(v[1]-t[1])
    g = {s: 0}; closed = set(); q = [(h(s), (1 if lowg else -1)*0, 0, s)]; cnt = 0; ex = 0
    while q:
        f, k, _, u = heapq.heappop(q)
        if u in closed or (1 if lowg else -1)*g[u] != k: continue
        if u == t: return ex
        closed.add(u); ex += 1
        x, y = u
        for dx, dy in ((0,-1),(-1,0),(1,0),(0,1)):
            v = (x+dx, y+dy)
            if (u, v) in cost:
                nv = g[u] + cost[(u, v)]
                if nv < g.get(v, 1e9):
                    g[v] = nv; cnt += 1; heapq.heappush(q, (nv + h(v), (1 if lowg else -1)*nv, cnt, v))
    return ex
w = int(sys.argv[1]); sym = sys.argv[2] == 'sym'
rng = random.Random(int(sys.argv[4]) if len(sys.argv) > 4 else 1); a = b = 0; n = int(sys.argv[3]) if len(sys.argv) > 3 else 300
for i in range(n):
    c = world(w, sym, rng)
    s = (rng.randrange(w), rng.randrange(w)); t = (rng.randrange(w), rng.randrange(w))
    a += astar(w, c, s, t, True); b += astar(w, c, s, t, False)
print('w=%d %s A*v1(lowg)=%.1f A*v2(highg)=%.1f' % (w, sys.argv[2], a/n, b/n))
