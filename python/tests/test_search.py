"""Tests of the Python interface of PBeFS."""

import io

import numpy as np
import pytest

import pbefs


def test_fig_3_28():
    d = pbefs.EightPuzzle()
    for r in (pbefs.astar(d), pbefs.idastar(d), pbefs.hda(d, 4)):
        assert r.solved and r.cost == 26 and len(r.path) == 27
        assert r.path[0] == pbefs.FIG_3_28 and r.path[-1] == d.goal()
        assert r.trace.of("expand")["id"].size == r.stats["expanded"]


def test_h1_expands_more():
    d1, d2 = (
        pbefs.EightPuzzle(heuristic="h1"),
        pbefs.EightPuzzle(heuristic="h2"),
    )
    a1, a2 = pbefs.astar(d1), pbefs.astar(d2)
    assert a1.cost == a2.cost == 26
    assert a1.stats["expanded"] > a2.stats["expanded"]


@pytest.mark.parametrize("dist", ["Z", "A", "H"])
def test_hda_interleaved_is_deterministic(dist):
    d = pbefs.EightPuzzle()
    r1, r2 = pbefs.hda(d, 4, dist=dist), pbefs.hda(d, 4, dist=dist, slice=1)
    assert r1.cost == 26
    for k in r1.trace.arrays:
        assert np.array_equal(r1.trace[k], r2.trace[k])
    assert set(r1.trace["worker"].tolist()) == {0, 1, 2, 3}


@pytest.mark.skipif(not pbefs.HAS_THREADS, reason="no threads")
def test_hda_threads():
    r = pbefs.hda(pbefs.EightPuzzle(), 4, executor="threads")
    assert r.cost == 26


def test_grid():
    g = pbefs.Grid.random(32, seed=3, moves=8)
    a, h = pbefs.astar(g), pbefs.hda(g, 3)
    assert a.solved and abs(a.cost - h.cost) < 1e-9
    assert a.path[0] == g.start and a.path[-1] == g.goal
    assert pbefs.astar(pbefs.Grid.random(32, seed=1)).status == "unsolvable"


def test_jsonl_roundtrip():
    d = pbefs.EightPuzzle()
    r = pbefs.hda(d, 2)
    buf = io.StringIO()
    r.write_jsonl(buf)
    back = pbefs.read_trace(buf.getvalue().splitlines(), d)
    assert back.cost == r.cost and back.path == r.path
    for k in ("kind", "worker", "step", "id", "parent", "g", "h", "f", "size"):
        assert np.array_equal(
            back.trace[k], r.trace[k].astype(back.trace[k].dtype)
        )


def test_errors():
    with pytest.raises(ValueError):
        pbefs.EightPuzzle((1, 2, 3))
    with pytest.raises(ValueError):
        pbefs.hda(pbefs.EightPuzzle(heuristic="h1"), 2, dist="Z")


def test_grid_searches():
    g = pbefs.Grid.open(24, walls=[(x, 5) for x in range(4, 20)])
    d, a, w = pbefs.dijkstra(g), pbefs.astar(g), pbefs.astar(g, weight=2)
    assert d.solved and abs(d.cost - a.cost) < 1e-9
    assert a.cost <= w.cost <= 2 * a.cost + 1e-9
    assert d.stats["expanded"] >= a.stats["expanded"]
    gb = pbefs.greedy(g)
    assert gb.solved
    assert gb.trace.of("expand")["id"].size == gb.stats["expanded"]
    m = pbefs.Grid.maze(21, seed=1)
    assert pbefs.astar(m).solved


def test_owners():
    g = pbefs.Grid.random(16)
    for dist in "ZAHP":
        o = g.owners(dist, 4)
        assert o.shape == (16, 16)
        assert set(o[o >= 0].tolist()) <= {0, 1, 2, 3}
        assert (o < 0).sum() == sum(r.count("#") for r in g.rows)


def test_distributions():
    walls = [(x, 6) for x in range(6, 26)] + [(25, y) for y in range(6, 26)]
    g = pbefs.Grid.open(32, moves=8, walls=walls)
    cost = pbefs.astar(g, cap=1).cost
    for dist in ("Z", "A", "H", "P", "CZ"):
        r = pbefs.hda(g, 4, dist=dist, events=["expand", "message"])
        assert abs(r.cost - cost) < 1e-9
        # each cell is expanded by the worker that owns it
        own = g.owners(dist, 4)
        ex = r.trace.of("expand")
        cells = ex["id"].astype(int)
        assert (own[cells // g.width, cells % g.width] == ex["worker"]).all()
        # the messages of the trace are the nodes sent of the stats
        st = r.stats
        assert int(r.trace.of("message")["size"].sum()) == st["sent"]
        assert abs(st["co"] - st["sent"] / st["generated"]) < 1e-12
        assert abs(st["lb"] - max(st["expanded_by"]) * 4
                   / st["expanded"]) < 1e-12


def test_15puzzle_pdb():
    start = pbefs.FifteenPuzzle().walk(40, seed=1)
    costs = set()
    for h in ("h1", "h2", "555"):
        p = pbefs.FifteenPuzzle(start, h)
        assert p.heuristics([p.goal()]) == [0]
        costs.add(pbefs.astar(p, cap=1).cost)
    assert costs == {28}


def test_replanner_walls():
    g = pbefs.Grid.open(20, walls=[(x, 9) for x in range(3, 17)])
    algos = ["lpa", "astar"] + (["hdlpa"] if pbefs.HAS_THREADS else [])
    reps = [pbefs.GraphReplanner(g, a, 3) for a in algos]
    first = [r.solve() for r in reps]
    assert all(abs(x.cost - first[0].cost) < 1e-9 for x in first)
    walls = set()
    for cell in [(10, 3), (2, 9), (17, 9), (0, 5), (10, 3)]:
        cost = 1 if cell in walls else 0
        (walls.discard if cost else walls.add)(cell)
        for r in reps:
            r.set_cell(cell, cost)
        res = [r.solve() for r in reps]
        assert all(x.status == res[1].status for x in res)
        if res[1].solved:
            assert all(abs(x.cost - res[1].cost) < 1e-9 for x in res)
    lpa = reps[0].solve()
    assert lpa.stats["expanded"] == 0  # nothing changed since
    with pytest.raises(ValueError):
        reps[0].move_to((1, 1))
    with pytest.raises(ValueError):
        reps[0].set_cell(g.goal, 0)


def test_fog_walk():
    from pbefs import fog

    maze = pbefs.Grid.maze(21, seed=3, moves=8, loops=0.15)
    algos = ["dstarlite", "astar"] + (
        ["hddstarlite"] if pbefs.HAS_THREADS else []
    )
    w = fog.fog_walk(maze, algos, radius=2)
    assert w.agree() and w.steps[-1].robot == maze.goal
    assert w.steps[0].robot == maze.start
    t = w.totals()
    assert t[0] < t[1]  # D* Lite expands less than A* from scratch
    back = fog.FogWalk.from_json(w.to_json())
    assert back.totals() == t and len(back.steps) == len(w.steps)
    for j in (0, len(w.steps)):
        assert "<svg" in fog.fog_svg(w, j)
    with pytest.raises(ValueError):
        fog.fog_walk(maze, ["lpa"])


def test_graph_replanner():
    # a ring of 6 nodes, both ways, from 0 to 3: two routes of cost 30
    pos = [(0, 0), (1, 0), (2, 0), (2, 1), (1, 1), (0, 1)]
    arcs = []
    for u in range(6):
        v = (u + 1) % 6
        arcs += [(u, v, 10), (v, u, 10)]
    g = pbefs.Graph(pos, arcs, 0, 3, scale=10)
    algos = ["lpa", "astar"] + (["hdlpa"] if pbefs.HAS_THREADS else [])
    reps = [pbefs.GraphReplanner(g, a, 2) for a in algos]
    assert all(r.solve().cost == 30 for r in reps)
    for arc, cost in [(0, 50), (11, 50), (0, 10), (6, 40)]:
        for r in reps:
            r.set_cost(arc, cost)
        res = [r.solve() for r in reps]
        assert len({x.cost for x in res}) == 1 and res[0].path[0] == 0
    for r in reps:
        r.set_blocked(1)
    res = [r.solve() for r in reps]
    assert {x.cost for x in res} == {70} and res[0].path == [0, 5, 4, 3]
    assert reps[0].solve().stats["expanded"] == 0  # nothing changed since
    assert reps[0].cost(6) == 40
    with pytest.raises(ValueError):
        reps[0].set_cost(0, 5)  # below the scale times the distance
    with pytest.raises(ValueError):
        reps[0].set_blocked(3)  # the goal
    with pytest.raises(ValueError):
        reps[0].move_to(5)  # LPA* keeps its start
    with pytest.raises(ValueError):
        pbefs.Graph(pos, [(0, 2, 10)], 0, 3, scale=10)


def test_traffic_day():
    from pbefs import traffic

    city = traffic.City.generate(12, 8, seed=2)
    algos = ["lpa", "astar"] + (["hdlpa"] if pbefs.HAS_THREADS else [])
    day = traffic.traffic_day(city, algos, ticks=20, seed=3)
    assert day.agree() and len(day.ticks) == 21
    t = day.totals()
    assert t[0] < t[1]  # LPA* expands less than A* from scratch
    kinds = day.by_kind()
    assert set(kinds) <= set(traffic.KINDS)
    if "raised elsewhere" in kinds:
        mean = kinds["raised elsewhere"][1]
        assert mean[0] < mean[1]
    back = traffic.TrafficDay.from_json(day.to_json())
    assert back.totals() == t and back.by_kind() == kinds
    for j in (0, 5, len(day.ticks)):
        assert "<svg" in traffic.traffic_svg(day, j)
    drive = traffic.traffic_day(city, ["dstarlite", "astar"], ticks=80,
                                seed=4, drive=True)
    assert drive.agree()
    assert all(x.paths[1][0] == x.car for x in drive.ticks)
    with pytest.raises(ValueError):
        traffic.traffic_day(city, ["lpa"], drive=True)


def test_knapsack_schemes():
    from pbefs import knapsack

    for seed in (1, 2, 3):
        kp = pbefs.Knapsack.random(13, seed=seed, correlation=1)
        opt = kp.optimum()
        runs = [pbefs.branch_and_bound(kp, "sequential", s)
                for s in pbefs.SELECTIONS]
        runs.append(pbefs.branch_and_bound(kp, locality=0.25))
        if pbefs.HAS_THREADS:
            runs += [pbefs.branch_and_bound(kp, s, threads=3)
                     for s in ("shared", "stealing", "distributed")]
            runs.append(pbefs.branch_and_bound(kp, "affinity", threads=3,
                                               locality=0.25))
        for r in runs:
            assert r.status == "optimal" and r.value == opt
            taken = [i for i, t in enumerate(r.x) if t]
            assert sum(kp.weights[i] for i in taken) <= kp.capacity
            assert sum(kp.profits[i] for i in taken) == opt
            ev = r.trace.of("evaluate")
            assert ev["id"].size == r.stats["evaluated"]
            depth = np.array([int(i).bit_length() - 1 for i in ev["id"]])
            assert (depth == ev["other"]).all()  # the id gives the depth
        assert "<svg" in knapsack.bnb_svg(runs[:3], 2, 5, 10)
        back = knapsack.results_from_json(knapsack.results_to_json(runs))
        assert [r.value for r in back] == [r.value for r in runs]
    with pytest.raises(ValueError):
        pbefs.branch_and_bound(kp, "nonesuch")


def test_knapsack_replanner():
    from pbefs import knapsack

    kp = pbefs.Knapsack.random(14, seed=2, correlation=1)
    day = knapsack.knapsack_day(kp, changes=10, seed=3)
    assert day.agree() and len(day.ticks) == 11
    t = day.totals()
    assert t[0] < t[1]  # the repair evaluates less than from scratch
    back = knapsack.KnapsackDay.from_json(day.to_json())
    assert back.totals() == t
    rp = pbefs.KnapsackReplanner(kp)
    first = rp.solve()
    assert first.value == kp.optimum() and first.leaves
    rp.set_capacity(kp.capacity - 10)
    lo, hi = rp.profit_range(3)
    rp.set_profit(3, hi)
    a, b = rp.solve(), rp.scratch()
    assert a.value == b.value == rp.optimum()
    assert a.repair["leaves"] == len(first.leaves)
    with pytest.raises(ValueError):
        rp.set_profit(3, hi + 1)
    for j in (0, 3, len(day.ticks)):
        assert "<svg" in knapsack.day_svg(day, j)


def _legal_moves(path):
    """True if each step of a path of the Towers of Hanoi moves the top disk
    of a peg onto a larger one or onto an empty peg."""
    for a, b in zip(path, path[1:]):
        moved = [d for d in range(len(a)) if a[d] != b[d]]
        if len(moved) != 1:
            return False
        d = moved[0]
        if any(a[e] == a[d] or a[e] == b[d] for e in range(d)):
            return False  # a smaller disk on the peg it leaves or enters
    return True


@pytest.mark.parametrize("disks", [8, 10])
def test_hanoi_searches(disks):
    fs = pbefs.frame_stewart(disks)
    assert (pbefs.frame_stewart(8), pbefs.frame_stewart(12)) == (33, 81)
    parts = [(4, disks - 4)]
    h = pbefs.Hanoi(disks, heuristic=parts)
    blind = h.with_heuristic(())
    both = h.with_heuristic(parts + [(2, disks - 2)])
    runs = [pbefs.astar(blind, events=[]),
            pbefs.astar(h, events=["expand"]), pbefs.astar(both, events=[]),
            pbefs.astar(h, layout="wide", events=[]), pbefs.sorted_ddd(h),
            pbefs.sorted_ddd(h, dive=False)]
    for r in runs:
        assert r.solved and r.cost == fs and len(r.path) == fs + 1
        assert r.path[0] == h.start and r.path[-1] == h.goal()
        assert _legal_moves(r.path)
    compact, wide, ddd, least = runs[1], runs[3], runs[4], runs[5]
    assert compact.stats["expanded"] == wide.stats["expanded"]
    assert compact.stats["bytes"] < wide.stats["bytes"]
    assert runs[2].stats["expanded"] <= compact.stats["expanded"]
    assert blind.disks == disks and runs[0].stats["expanded"] > \
        compact.stats["expanded"]
    # the layers f below the optimum are those of A* [Theorem 4.19]
    assert compact.trace.dropped == 0
    f = compact.trace.of("expand")["f"].astype(int)
    a = np.bincount(f, minlength=fs + 1)
    for r in (ddd, least):
        lay = r.report["layers"]
        assert list(lay[:fs]) == list(a[:fs])
        assert r.report["peak_bytes"] < compact.stats["bytes"]
    assert least.stats["expanded"] >= ddd.stats["expanded"]
    hs = h.heuristics([h.start, h.goal()])
    assert 0 < hs[0] <= fs and hs[1] == 0
    with pytest.raises(ValueError):
        pbefs.Hanoi(9)
    with pytest.raises(ValueError):
        pbefs.Hanoi(8, heuristic=[(4, 3)])


def test_hanoi_views():
    from pbefs import hanoi

    s = hanoi.hanoi_study(8)
    assert s.moves == 33 and s.names[0] == "blind"
    assert len(s.values) == len(s.names) and s.values[1][-1] == 0
    for j in (0, 1, s.moves, s.moves + 1):
        assert "<svg" in hanoi.hanoi_svg(s, j)


def test_cube_turns():
    from pbefs import rubik

    start = pbefs.Cube.random_walk(30, 7)
    assert pbefs.Cube.scramble("R U R' U'").apply(
        pbefs.parse_moves("U R U' R'")).is_solved()
    solved = rubik.facelets(pbefs.Cube())
    assert solved == [k for k in range(6) for _ in range(9)]
    for m in range(18):
        before, after = rubik.facelets(start), rubik.facelets(start.apply([m]))
        assert sorted(after) == sorted(solved)
        # the stickers of the layer go where the turn of its face takes them
        axis = rubik._NORMALS[m // 3]
        for i in range(54):
            p, k = rubik._sticker(i)
            if rubik._dot(p, axis) == 1:
                a = rubik.turn_angle(m)
                q = tuple(round(x) for x in rubik._rotate(p, axis, a))
                n = tuple(round(x) for x in
                          rubik._rotate(rubik._NORMALS[k], axis, a))
                j = rubik._ON[(q, rubik._NORMALS.index(n))]
            else:
                j = i
            assert after[j] == before[i], (m, i)
    assert "<polygon" in rubik.cube_svg(before, 100, 100, 200, 4, 0.5)


@pytest.mark.skipif(not pbefs.HAS_RUBIK, reason="no tables of the cube")
def test_cube_solve():
    cube = pbefs.Cube.scramble("R U2 F' L D'")
    a = pbefs.solve_cube(cube, "corners", threads=4)
    b = pbefs.solve_cube(cube, "corners + 4 edges", threads=4)
    assert a.cost == b.cost == 5 and a.generated >= b.generated
    assert cube.apply(a.moves).is_solved() and cube.apply(b.moves).is_solved()
    for r in (a, b):  # admissible on every cube of the path, 0 when solved
        assert len(r.path_h) == r.cost + 1 and r.path_h[-1] == 0
        assert all(h <= r.cost - i for i, h in enumerate(r.path_h))
    assert [i[0] for i in a.iterations][-1] == a.cost
    assert sum(i[2] for i in a.iterations) == a.generated
    t = pbefs.cube_tables("corners + 4 edges", "nibble", threads=4)
    assert [x["entries"] for x in t] == [88179840, 190080, 190080]
    assert t[0]["bytes"] == 88179840 // 2
    m = pbefs.cube_tables("corners + 4 edges", "mod3", threads=4)
    assert m[0]["histogram"] == t[0]["histogram"]
    assert m[0]["bytes"] < t[0]["bytes"]
    with pytest.raises(ValueError):
        pbefs.solve_cube(cube, "nonesuch")


def test_cube_trace():
    import os

    from pbefs import rubik

    path = os.path.join(os.path.dirname(__file__), "..", "..", "notebooks",
                        "traces", "rubik.json")
    with open(path) as f:
        day = rubik.day_from_json(f.read())
    start = pbefs.Cube.scramble(day.scramble)
    assert tuple(day.start) == start.values
    costs = {r.cost for r in day.results} | {r.cost for r in day.encodings}
    assert costs == {len(day.results[0].moves)}
    assert day.states()[-1].is_solved()
    for r in day.results + day.encodings + ([day.pida] if day.pida else []):
        assert len(r.path_h) == r.cost + 1 and r.path_h[-1] == 0
        assert all(h <= r.cost - i for i, h in enumerate(r.path_h))
    for j in (0, 3, len(rubik._frames(day)) - 1):
        assert "<polygon" in rubik.solve_svg(day, j)


def _sizes(box):
    import re

    return {re.search(r'viewBox="0 0 ([\d.]+) ([\d.]+)"',
                      box.render(box, i)).groups()
            for i in range(len(box.frames))}


def test_players_keep_their_size():
    # every frame of a player, the summary too, has the size of the first,
    # since a GIF takes the size of its first frame
    pytest.importorskip("ipywidgets")
    from pbefs import fog, gridviews, knapsack, traffic, widgets

    d = pbefs.EightPuzzle()
    runs = [pbefs.astar(d), pbefs.idastar(d), pbefs.hda(d, 4)]
    wall = [(x, 6) for x in range(6, 26)] + [(25, y) for y in range(6, 26)]
    grid = pbefs.Grid.open(32, moves=8, walls=wall)
    ev = ["expand", "generate", "message"]
    kp = pbefs.Knapsack.random(12, seed=2, correlation=1)
    city = traffic.City.generate(12, 8, seed=2)
    maze = pbefs.Grid.maze(21, seed=3, moves=8, loops=0.15)
    players = [
        widgets.path_player(runs[0]),
        widgets.race_player(runs, frames=30),
        gridviews.grid_race_player(
            [pbefs.dijkstra(grid, events=ev[:2]),
             pbefs.astar(grid, events=ev[:2])], frames=30),
        gridviews.hda_race_player(
            [pbefs.hda(grid, 4, dist=x, events=ev) for x in "ZA"],
            frames=30),
        fog.fog_player(fog.fog_walk(maze, ["dstarlite", "astar"])),
        traffic.traffic_player(
            traffic.traffic_day(city, ["lpa", "astar"], ticks=12, seed=3)),
        knapsack.bnb_player(
            [pbefs.branch_and_bound(kp, "sequential", s)
             for s in ("best_first", "depth_first")], frames=20),
    ]
    for box in players:
        assert len(_sizes(box)) == 1
