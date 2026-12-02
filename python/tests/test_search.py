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
    reps = [pbefs.Replanner(g, a, 3) for a in algos]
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
