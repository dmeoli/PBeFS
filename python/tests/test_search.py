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
