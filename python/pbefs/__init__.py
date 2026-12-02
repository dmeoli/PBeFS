"""Python interface of PBeFS: the searches run in the C++ of the library,
and each returns its result with the trace of its events.

A domain is an instance of :class:`EightPuzzle`, :class:`FifteenPuzzle`
or :class:`Grid`; :func:`astar`, :func:`idastar` and :func:`hda` run a
search on it and return a :class:`Result`, whose ``trace`` holds the
events recorded by the TraceRecorder of PBeFS, a NumPy array per field.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import _core

__all__ = [
    "EightPuzzle",
    "FifteenPuzzle",
    "Grid",
    "Result",
    "Trace",
    "astar",
    "idastar",
    "hda",
    "random_grid",
    "read_trace",
    "FIG_3_28",
    "HAS_THREADS",
    "EVENT_KINDS",
]

HAS_THREADS: bool = _core.HAS_THREADS
EVENT_KINDS: list[str] = list(_core.EVENT_KINDS)

# the start of figure 3.28 of Russell and Norvig (3rd edition), cost 26,
# with the goal of Korf (the blank in the top-left corner)
FIG_3_28 = (7, 2, 4, 5, 0, 6, 8, 3, 1)


class _Puzzle:
    """A sliding-tile puzzle of side ``side``, the blank 0, cell by cell."""

    side = 0

    def __init__(self, tiles=None, heuristic: str = "h2"):
        n = self.side * self.side
        self.tiles = (
            tuple(range(n)) if tiles is None else tuple(int(t) for t in tiles)
        )
        if sorted(self.tiles) != list(range(n)):
            raise ValueError(f"a board of {n} distinct tiles 0..{n - 1}")
        self.heuristic = heuristic

    def goal(self) -> tuple:
        return tuple(range(self.side * self.side))

    def decode(self, state_id: int) -> tuple:
        """The tiles of a state of the trace, 4 bits per cell."""
        s = int(state_id)
        return tuple((s >> (4 * c)) & 15 for c in range(self.side * self.side))

    def _run(self, options):
        f = _core.run_8puzzle if self.side == 3 else _core.run_15puzzle
        return f(list(self.tiles), self.heuristic, options)

    def __repr__(self):
        return f"{type(self).__name__}({self.tiles}, heuristic={self.heuristic!r})"


class EightPuzzle(_Puzzle):
    """The 8-puzzle, with h1 (misplaced tiles) or h2 (Manhattan distance)."""

    side = 3

    def __init__(self, tiles=FIG_3_28, heuristic: str = "h2"):
        super().__init__(tiles, heuristic)


class FifteenPuzzle(_Puzzle):
    """The 15-puzzle, with h1 or h2."""

    side = 4


class Grid:
    """A grid map, a string per row: ``#`` or ``@`` blocked, a digit the
    cost of the cell, any other character cost 1; ``moves`` is 4 or 8."""

    def __init__(self, rows, start, goal, moves: int = 8):
        self.rows = [str(r) for r in rows]
        self.width, self.height = len(self.rows[0]), len(self.rows)
        self.start, self.goal, self.moves = tuple(start), tuple(goal), moves

    def decode(self, state_id: int) -> tuple:
        """The cell (x, y) of a state of the trace."""
        s = int(state_id)
        return s % self.width, s // self.width

    def _run(self, options):
        (sx, sy), (gx, gy) = self.start, self.goal
        return _core.run_grid(self.rows, sx, sy, gx, gy, self.moves, options)

    @classmethod
    def random(
        cls, side: int = 32, p: float = 0.25, seed: int = 3, moves: int = 8
    ):
        """The random map of PBeFS, from the bottom-left to the bottom-right
        corner."""
        return cls(
            random_grid(side, side, p, seed),
            (0, side - 1),
            (side - 1, side - 1),
            moves,
        )


def random_grid(
    width: int, height: int, p: float = 0.25, seed: int = 1
) -> list[str]:
    return list(_core.random_grid(width, height, p, seed))


@dataclass
class Trace:
    """The events of a search, a NumPy array per field of TraceRecord:
    ``kind`` (an index of :data:`EVENT_KINDS`), ``worker``, ``step``,
    ``id``, ``parent``, ``size``, ``g``, ``h``, ``f`` and ``other``."""

    arrays: dict
    workers: int
    dropped: int

    def __len__(self):
        return len(self.arrays["kind"])

    def __getitem__(self, name):
        return self.arrays[name]

    def mask(self, kind: str) -> np.ndarray:
        return self.arrays["kind"] == EVENT_KINDS.index(kind)

    def of(self, kind: str) -> dict:
        """The events of one kind, a NumPy array per field."""
        m = self.mask(kind)
        return {k: v[m] for k, v in self.arrays.items()}

    def to_dicts(self, kinds=None) -> list[dict]:
        """The events as a list of dicts, as in the JSONL traces of
        TraceSearch."""
        out = []
        a = self.arrays
        for i in range(len(self)):
            k = EVENT_KINDS[a["kind"][i]]
            if kinds and k not in kinds:
                continue
            out.append(
                {
                    "e": k,
                    "w": int(a["worker"][i]),
                    "t": int(a["step"][i]),
                    "id": int(a["id"][i]),
                    "parent": int(a["parent"][i]),
                    "g": float(a["g"][i]),
                    "h": float(a["h"][i]),
                    "f": float(a["f"][i]),
                    "size": int(a["size"][i]),
                    "other": int(a["other"][i]),
                }
            )
        return out


_FIELDS = {
    "expand": ("id", "g", "h", "f", "parent"),
    "generate": ("id", "parent", "g", "h"),
    "duplicate": ("id", "g"),
    "push": ("size",),
    "pop": ("size",),
    "message": ("to", "size"),
    "threshold": ("g",),
    "solution": ("g",),
}


def _write_jsonl(result, out) -> None:
    """Writes the trace and the result as tools/TraceSearch does: a header
    line, an event per line, the ids in hexadecimal, and the result."""
    import json

    t = result.trace
    out.write(
        json.dumps(
            {
                "trace": "PBeFS",
                "version": 1,
                "workers": t.workers,
                "events": len(t),
                "dropped": t.dropped,
            },
            separators=(",", ":"),
        )
        + "\n"
    )
    a = t.arrays
    for i in range(len(t)):
        k = EVENT_KINDS[a["kind"][i]]
        e = {"e": k, "w": int(a["worker"][i]), "t": int(a["step"][i])}
        for f in _FIELDS.get(k, ()):
            if f in ("id", "parent"):
                if f == "parent" and k == "expand" and not a["other"][i]:
                    continue
                e[f] = format(int(a[f][i]), "x")
            elif f == "to":
                e[f] = int(a["other"][i])
            elif f == "size":
                e[f] = int(a["size"][i])
            else:
                v = float(a[f][i])
                e[f] = int(v) if v.is_integer() else v
        out.write(json.dumps(e, separators=(",", ":")) + "\n")
    out.write(
        json.dumps(
            {
                "result": result.status,
                "cost": result.cost,
                "path": [format(int(s), "x") for s in result.ids],
                "stats": result.stats,
            },
            separators=(",", ":"),
        )
        + "\n"
    )


def read_trace(lines, domain, algorithm: str = "recorded") -> "Result":
    """A Result from a trace in the format of tools/TraceSearch (a file
    object or a list of lines), whose states are decoded by the domain."""
    import json

    cols = {
        k: []
        for k in (
            "kind",
            "worker",
            "step",
            "id",
            "parent",
            "size",
            "g",
            "h",
            "f",
            "other",
        )
    }
    head, res = {}, {}
    for line in lines:
        line = line.strip()
        if not line:
            continue
        e = json.loads(line)
        if "trace" in e:
            head = e
            continue
        if "result" in e:
            res = e
            continue
        k = e["e"]
        cols["kind"].append(EVENT_KINDS.index(k))
        cols["worker"].append(e["w"])
        cols["step"].append(e["t"])
        cols["id"].append(int(e.get("id", "0"), 16))
        cols["parent"].append(int(e.get("parent", "0"), 16))
        cols["size"].append(e.get("size", 0))
        g = e.get("g", e.get("bound", 0))
        cols["g"].append(float("nan") if g is None else g)
        cols["h"].append(e.get("h", 0) or 0)
        cols["f"].append(e.get("f", 0) or 0)
        cols["other"].append(
            e.get(
                "to",
                e.get("depth", 1 if "parent" in e and k == "expand" else 0),
            )
        )
    types = {
        "kind": np.uint8,
        "worker": np.uint32,
        "step": np.uint64,
        "id": np.uint64,
        "parent": np.uint64,
        "size": np.uint64,
        "g": float,
        "h": float,
        "f": float,
        "other": np.uint32,
    }
    arrays = {k: np.asarray(v, dtype=types[k]) for k, v in cols.items()}
    trace = Trace(
        arrays, int(head.get("workers", 1)), int(head.get("dropped", 0))
    )
    ids = [int(s, 16) for s in res.get("path", [])]
    return Result(
        algorithm,
        domain,
        res.get("result", "unknown"),
        float(res.get("cost", 0)),
        [domain.decode(s) for s in ids],
        dict(res.get("stats", {})),
        trace,
        ids,
    )


@dataclass
class Result:
    """The result of a search: status, cost, the path (as states of the
    domain), the counters of PBeFS and the trace."""

    algorithm: str
    domain: object
    status: str
    cost: float
    path: list
    stats: dict
    trace: Trace = field(repr=False)
    ids: list = field(default_factory=list, repr=False)

    @property
    def solved(self) -> bool:
        return self.status == "solved"

    def write_jsonl(self, out) -> None:
        """Writes the trace in the format of tools/TraceSearch."""
        _write_jsonl(self, out)


def _options(
    algo,
    threads=1,
    dist="Z",
    executor="interleaved",
    slice=1,
    batch=1,
    cap=1 << 20,
    limit=0,
):
    o = _core.RunOptions()
    o.algo, o.threads, o.dist, o.executor = algo, threads, dist, executor
    o.slice, o.batch, o.cap, o.limit = slice, batch, cap, limit
    return o


def _result(name, domain, r) -> Result:
    trace = Trace(dict(r["events"]), int(r["workers"]), int(r["dropped"]))
    ids = [int(s) for s in r["path"]]
    return Result(
        name,
        domain,
        r["status"],
        r["cost"],
        [domain.decode(s) for s in ids],
        dict(r["stats"]),
        trace,
        ids,
    )


def astar(domain, *, cap: int = 1 << 20, limit: int = 0) -> Result:
    """A* on the domain."""
    return _result(
        "A*", domain, domain._run(_options("astar", cap=cap, limit=limit))
    )


def idastar(domain, *, cap: int = 1 << 20, limit: int = 0) -> Result:
    """IDA* on the domain."""
    return _result(
        "IDA*", domain, domain._run(_options("idastar", cap=cap, limit=limit))
    )


def hda(
    domain,
    threads: int = 4,
    *,
    dist: str = "Z",
    executor: str = "interleaved",
    slice: int = 1,
    batch: int = 1,
    cap: int = 1 << 20,
    limit: int = 0,
) -> Result:
    """HDA* with ``threads`` workers and the distribution ``dist``: Z
    (Zobrist), A (abstract Zobrist), H (hash of the state) or P (perfect
    hash). On the executor ``interleaved`` the workers take turns on one
    thread, ``slice`` turns each, the same at every run; ``threads`` runs
    them on threads, where they are available."""
    o = _options("hda", threads, dist, executor, slice, batch, cap, limit)
    return _result(f"HDA*[{dist}]", domain, domain._run(o))
