"""Python interface of PBeFS: the searches run in the C++ of the library,
and each returns its result with the trace of its events.

A domain is an instance of :class:`EightPuzzle`, :class:`FifteenPuzzle`,
:class:`Grid` or :class:`Hanoi`; :func:`astar` (weighted with a weight,
with the compact or the wide layout), :func:`dijkstra`, :func:`greedy`,
:func:`idastar`, :func:`hda` and, on the Towers of Hanoi,
:func:`sorted_ddd` run a search on it and return a :class:`Result`, whose ``trace`` holds the events recorded by the
TraceRecorder of PBeFS, a NumPy array per field. A :class:`GraphReplanner`
keeps an incremental search (LPA*, D* Lite, HD-LPA*, HD-D* Lite) on a
:class:`Graph`, between the changes of the costs of its arcs, of its
blocked nodes and of the place of its robot, or on a :class:`Grid`, between
the changes of its cells and the moves of its robot, or runs A* from
scratch at each of them, to compare with it. :func:`branch_and_bound` runs
the Branch-and-Bound of PBeFS on a :class:`Knapsack` by a scheme and a
selection, and a :class:`KnapsackReplanner` keeps its incremental
Branch-and-Bound between the changes of the capacity and of the profits.
A :class:`Cube` is Rubik's cube in the half-turn metric; :func:`solve_cube`
runs IDA* (iteration by iteration) or PIDA* on it with the pattern
databases of PBeFS, and :func:`cube_tables` gives their sizes and the
histograms of their values, in each encoding.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import _core

__all__ = [
    "BBResult",
    "Cube",
    "CubeResult",
    "EightPuzzle",
    "FifteenPuzzle",
    "Graph",
    "GraphReplanner",
    "Grid",
    "Hanoi",
    "Knapsack",
    "KnapsackReplanner",
    "Result",
    "Trace",
    "astar",
    "branch_and_bound",
    "cube_tables",
    "dijkstra",
    "greedy",
    "idastar",
    "hda",
    "frame_stewart",
    "random_grid",
    "read_trace",
    "sorted_ddd",
    "solve_cube",
    "DISTRIBUTIONS",
    "FIG_3_28",
    "HAS_RUBIK",
    "HAS_THREADS",
    "EVENT_KINDS",
    "SCHEMES",
    "SELECTIONS",
    "CUBE_HEURISTICS",
    "CUBE_ENCODINGS",
]

HAS_THREADS: bool = _core.HAS_THREADS
#: the pattern databases of the cube are built natively, not in WebAssembly
HAS_RUBIK: bool = hasattr(_core, "rubik_solve")
EVENT_KINDS: list[str] = list(_core.EVENT_KINDS)

# the start of figure 3.28 of Russell and Norvig (3rd edition), cost 26,
# with the goal of Korf (the blank in the top-left corner)
FIG_3_28 = (7, 2, 4, 5, 0, 6, 8, 3, 1)


class _Puzzle:
    """A sliding-tile puzzle of side ``side``, the blank 0, cell by cell,
    with the heuristic ``h1`` (misplaced tiles), ``h2`` (Manhattan
    distance), ``zero`` and, for the 15-puzzle, the additive pattern
    databases ``555`` and ``663`` (built at their first use, on one
    thread)."""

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

    def with_heuristic(self, heuristic: str):
        """The same puzzle with another heuristic."""
        return type(self)(self.tiles, heuristic)

    def decode(self, state_id: int) -> tuple:
        """The tiles of a state of the trace, 4 bits per cell."""
        s = int(state_id)
        return tuple((s >> (4 * c)) & 15 for c in range(self.side * self.side))

    def heuristics(self, boards) -> list:
        """The heuristic of the puzzle on each of the boards."""
        f = (
            _core.heuristics_8puzzle
            if self.side == 3
            else _core.heuristics_15puzzle
        )
        return list(f([list(b) for b in boards], self.heuristic))

    def walk(self, moves: int, seed: int = 1) -> tuple:
        """The board after the given random moves of the blank from the
        goal, never undoing the previous move."""
        import random

        rnd, n = random.Random(seed), self.side
        b, blank, last = list(self.goal()), 0, -1
        for _ in range(moves):
            r, c = divmod(blank, n)
            nxt = [
                blank + d
                for d, ok in (
                    (-n, r > 0), (n, r < n - 1), (-1, c > 0), (1, c < n - 1)
                )
                if ok and blank + d != last
            ]
            to = rnd.choice(nxt)
            b[blank], b[to] = b[to], b[blank]
            last, blank = blank, to
        return tuple(b)

    def _run(self, options):
        f = _core.run_8puzzle if self.side == 3 else _core.run_15puzzle
        return f(list(self.tiles), self.heuristic, options)

    def __repr__(self):
        name = type(self).__name__
        return f"{name}({self.tiles}, heuristic={self.heuristic!r})"


class EightPuzzle(_Puzzle):
    """The 8-puzzle."""

    side = 3

    def __init__(self, tiles=FIG_3_28, heuristic: str = "h2"):
        super().__init__(tiles, heuristic)


class FifteenPuzzle(_Puzzle):
    """The 15-puzzle."""

    side = 4


def frame_stewart(disks: int) -> int:
    """The least number of moves of the Towers of Hanoi with four pegs that
    takes the disks from one peg to another: min over k of 2 FS(k) + 2^(n-k)
    - 1, which Bousch (2014) proved optimal."""
    best = [0, 1]
    for n in range(2, disks + 1):
        best.append(min(2 * best[k] + 2 ** (n - k) - 1 for k in range(1, n)))
    return best[disks]


class Hanoi:
    """The Towers of Hanoi with four pegs and 8, 10 or 12 disks, a state
    the peg (0 to 3) of each disk from the smallest; the start puts them all
    on the peg 0 and the goal on the peg 3 unless given. The heuristic is
    0 for no partitions, else the largest over the partitions of the sum of
    the pattern databases of their ranges of disks, each partition the
    sizes of its ranges from the smallest disk (e.g. ``[(4, 4)]``, or
    ``[(4, 4), (2, 6)]`` for the larger of two additive heuristics); the
    tables are built at their first use, on one thread."""

    def __init__(self, disks: int = 8, start=None, goal=None,
                 heuristic=()):
        if disks not in (8, 10, 12):
            raise ValueError("the Towers of Hanoi of 8, 10 or 12 disks")
        self.disks = disks
        self.start = tuple(start) if start is not None else (0,) * disks
        self.goal_pegs = tuple(goal) if goal is not None else (3,) * disks
        for pegs in (self.start, self.goal_pegs):
            if len(pegs) != disks or any(not 0 <= q < 4 for q in pegs):
                raise ValueError(f"a peg 0..3 for each of the {disks} disks")
        self.heuristic = tuple(tuple(int(k) for k in ks) for ks in heuristic)
        for ks in self.heuristic:
            if sum(ks) != disks:
                raise ValueError(f"a partition of the {disks} disks")

    @property
    def heuristic_name(self) -> str:
        """``blind``, the partition (e.g. ``4+4``), or ``max(...)``."""
        names = ["+".join(map(str, ks)) for ks in self.heuristic]
        if not names:
            return "blind"
        return names[0] if len(names) == 1 else "max(" + ", ".join(names) + ")"

    def goal(self) -> tuple:
        return self.goal_pegs

    def with_heuristic(self, heuristic):
        """The same puzzle with another heuristic."""
        return Hanoi(self.disks, self.start, self.goal_pegs, heuristic)

    def encode(self, pegs) -> int:
        """The state of the pegs of the disks, two bits per disk."""
        return sum(int(q) << (2 * d) for d, q in enumerate(pegs))

    def decode(self, state_id: int) -> tuple:
        """The pegs of the disks of a state of the trace."""
        s = int(state_id)
        return tuple((s >> (2 * d)) & 3 for d in range(self.disks))

    def heuristics(self, states) -> list:
        """The heuristic of the puzzle on each of the states (pegs)."""
        return list(_core.heuristics_hanoi(
            self.disks, [self.encode(q) for q in states],
            self.encode(self.goal_pegs), [list(ks) for ks in self.heuristic]))

    def _run(self, options):
        return _core.run_hanoi(
            self.disks, self.encode(self.start), self.encode(self.goal_pegs),
            [list(ks) for ks in self.heuristic], options)

    def __repr__(self):
        return f"Hanoi({self.disks}, heuristic={self.heuristic_name!r})"


class Grid:
    """A grid map, a string per row: ``#`` or ``@`` blocked, a digit the
    cost of the cell, any other character cost 1; ``moves`` is 4 or 8, the
    heuristic ``h`` (the distance with those moves, Manhattan or octile)
    or ``zero``, and ``block`` the side of the blocks of the abstraction
    of AZH (the distribution A of HDA*)."""

    def __init__(self, rows, start, goal, moves: int = 8, heuristic: str = "h",
                 block: int = 4):
        self.rows = [str(r) for r in rows]
        self.width, self.height = len(self.rows[0]), len(self.rows)
        self.start, self.goal, self.moves = tuple(start), tuple(goal), moves
        self.heuristic, self.block = heuristic, block

    def with_heuristic(self, heuristic: str):
        """The same grid with another heuristic."""
        return Grid(self.rows, self.start, self.goal, self.moves, heuristic,
                    self.block)

    def decode(self, state_id: int) -> tuple:
        """The cell (x, y) of a state of the trace."""
        s = int(state_id)
        return s % self.width, s // self.width

    def blocked(self, x: int, y: int) -> bool:
        return self.rows[y][x] in "#@"

    def owners(self, dist: str, p: int, *, sample: int = 32768,
               seed: int = 1) -> np.ndarray:
        """The worker among p that owns each cell by the distribution dist
        of HDA* [see hda()], as a height x width array, -1 if blocked; a
        distribution built on a sample (e.g. CZ, the GF(2) code) is built
        on this grid, its start and its goal, as in hda()."""
        o = _options("hda", p, dist, sample=sample, seed=seed)
        o.block = self.block
        (sx, sy), (gx, gy) = self.start, self.goal
        r = _core.grid_owners(self.rows, sx, sy, gx, gy, self.moves,
                              self.heuristic, o)
        return np.asarray(r, dtype=int).reshape(self.height, self.width)

    def _run(self, options):
        (sx, sy), (gx, gy) = self.start, self.goal
        options.block = self.block
        return _core.run_grid(self.rows, sx, sy, gx, gy, self.moves,
                              self.heuristic, options)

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

    @classmethod
    def open(cls, side: int = 32, moves: int = 8, walls=()):
        """A free grid, from the bottom-left corner to the top-right one,
        with the given walls, each a cell (x, y) blocked."""
        rows = [["."] * side for _ in range(side)]
        for x, y in walls:
            rows[y][x] = "#"
        return cls(["".join(r) for r in rows], (0, side - 1), (side - 1, 0),
                   moves)

    @classmethod
    def maze(cls, side: int = 31, seed: int = 1, moves: int = 4,
             loops: float = 0.05):
        """A maze of odd side carved by a depth-first search from the
        top-left corner, with a fraction ``loops`` of its walls removed, from
        the top-left to the bottom-right corner."""
        import random

        rnd = random.Random(seed)
        side += 1 - side % 2
        g = [["#"] * side for _ in range(side)]
        stack, g[1][1] = [(1, 1)], "."
        while stack:
            x, y = stack[-1]
            nxt = [
                (x + dx, y + dy)
                for dx, dy in ((2, 0), (-2, 0), (0, 2), (0, -2))
                if 0 < x + dx < side - 1 and 0 < y + dy < side - 1
                and g[y + dy][x + dx] == "#"
            ]
            if not nxt:
                stack.pop()
                continue
            nx, ny = rnd.choice(nxt)
            g[(y + ny) // 2][(x + nx) // 2] = g[ny][nx] = "."
            stack.append((nx, ny))
        for y in range(1, side - 1):
            for x in range(1, side - 1):
                if g[y][x] == "#" and (x + y) % 2 and rnd.random() < loops:
                    g[y][x] = "."
        return cls(["".join(r) for r in g], (1, 1), (side - 2, side - 2),
                   moves)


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
    "update": ("id", "g", "rhs"),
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
            elif f == "rhs":
                v = float(a["f"][i])
                e[f] = int(v) if v.is_integer() else v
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
        cols["f"].append(e.get("f", e.get("rhs", 0)) or 0)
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
    #: what the sorted DDD-A* tells of its layers and of its memory (the
    #: expansions of each f, the bytes of CLOSED and of OPEN), else empty
    report: dict = field(default_factory=dict, repr=False)

    @property
    def solved(self) -> bool:
        return self.status == "solved"

    def write_jsonl(self, out) -> None:
        """Writes the trace in the format of tools/TraceSearch."""
        _write_jsonl(self, out)


def _mask(events) -> int:
    if events is None:
        return (1 << len(EVENT_KINDS)) - 1
    m = 0
    for e in events:
        m |= 1 << EVENT_KINDS.index(e)
    return m


def _options(algo, threads=1, dist="Z", executor="interleaved", slice=1,
             batch=1, cap=1 << 20, limit=0, weight=1.0, events=None,
             sample=32768, seed=1, layout="compact", dive=True):
    o = _core.RunOptions()
    o.algo, o.threads, o.dist, o.executor = algo, threads, dist, executor
    o.slice, o.batch, o.cap, o.limit = slice, batch, cap, limit
    o.weight, o.mask = float(weight), _mask(events)
    o.sample, o.seed = sample, seed
    o.layout, o.dive = layout, bool(dive)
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
        dict(r.get("report", {})),
    )


def astar(domain, *, weight: float = 1.0, cap: int = 1 << 20, limit: int = 0,
          events=None, layout: str = "compact") -> Result:
    """A* on the domain; with a weight w > 1, weighted A* (OPEN ordered by
    g + w h), whose path costs at most w times the optimum. ``events``
    restricts the kinds recorded (e.g. ``["expand"]``); ``layout`` is
    ``compact`` (the nodes without the parent where the domain allows it,
    and CLOSED in places of 8 bytes) or ``wide`` (the nodes with the
    parent, and places of 16 bytes), whose bytes the counter ``bytes``
    gives."""
    name = "A*" if weight == 1 else f"wA* (w = {weight:g})"
    if layout != "compact":
        name += f", {layout}"
    o = _options("astar", cap=cap, limit=limit, weight=weight, events=events,
                 layout=layout)
    return _result(name, domain, domain._run(o))


def sorted_ddd(domain, *, dive: bool = True, threads: int = 1,
               limit: int = 0) -> Result:
    """The sorted DDD-A* on the domain (the Towers of Hanoi): A* by layers
    of f with the duplicates dropped by sorting and CLOSED compressed,
    which takes first the bucket of largest g (``dive``) or of least g; it
    records no trace, and its ``report`` gives the expansions of each
    layer f and the bytes of CLOSED and of OPEN."""
    name = "sorted DDD-A*, " + ("largest g" if dive else "least g")
    o = _options("sddd", threads=threads, limit=limit, dive=dive)
    return _result(name, domain, domain._run(o))


def dijkstra(domain, *, cap: int = 1 << 20, limit: int = 0,
             events=None) -> Result:
    """Dijkstra's algorithm: A* on the domain with the heuristic zero."""
    o = _options("astar", cap=cap, limit=limit, events=events)
    return _result("Dijkstra", domain, domain.with_heuristic("zero")._run(o))


def greedy(domain, *, limit: int = 0) -> Result:
    """Greedy best-first search (GBFS, OPEN ordered by h); its trace has
    no events of OPEN, whose queues GreedySearch does not show."""
    o = _options("greedy", limit=limit)
    return _result("GBFS", domain, domain._run(o))


def idastar(domain, *, cap: int = 1 << 20, limit: int = 0,
            events=None) -> Result:
    """IDA* on the domain."""
    o = _options("idastar", cap=cap, limit=limit, events=events)
    return _result("IDA*", domain, domain._run(o))


#: the distributions of HDA* by name: those of a feature of the state,
#: and those built on a sample of the search space
DISTRIBUTIONS = {
    "Z": "Zobrist hashing of the features",
    "A": "Zobrist hashing of the abstract features (AZH)",
    "H": "the hash of the state, remixed",
    "P": "the perfect hash of the state modulo the workers",
    "CZ": "the GF(2) code: a key that vanishes on the moves of the sample",
    "KZ": "the kernel of the most frequent moves of the sample",
    "GAZ": "the transition graphs of the features cut greedily",
    "GRAZ": "the transition graphs cut by their sparsity",
    "FAZ": "the features the moves change most often ignored",
    "OZ": "the most frequent moves change no bit of the key",
    "DAHDA": "the groups of the features chosen greedily",
    "AHDA": "an abstraction of at most 1000 states",
}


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
    events=None,
    sample: int = 32768,
    seed: int = 1,
) -> Result:
    """HDA* with ``threads`` workers and the distribution ``dist``: Z
    (Zobrist), A (abstract Zobrist), H (hash of the state), P (perfect
    hash), or one built on a sample of ``sample`` expansions from the
    start, its table drawn from ``seed``: CZ (the GF(2) code of
    coded_kernel(), for these workers), KZ, GAZ, GRAZ, FAZ, OZ, DAHDA or
    AHDA [see DISTRIBUTIONS]. On the executor ``interleaved`` the workers
    take turns on one thread, ``slice`` turns each, the same at every run;
    ``threads`` runs them on threads, where they are available. The stats
    hold the communication overhead (``co``, the nodes sent over those
    generated) and the load balance (``lb``, the largest expansions of a
    worker over their mean) of the library."""
    o = _options("hda", threads, dist, executor, slice, batch, cap, limit,
                 events=events, sample=sample, seed=seed)
    return _result(f"HDA*[{dist}]", domain, domain._run(o))


class Graph:
    """A directed graph on the nodes 0, ..., n - 1, the node i at the
    position ``positions[i]`` = (x, y), with the arcs (u, v, cost) of
    ``arcs`` (numbered in their order) and integer costs, from ``start`` to
    ``goal``; the heuristic is the Manhattan distance times ``scale``, and
    each arc costs at least ``scale`` times the Manhattan distance of its
    ends, so that it is consistent."""

    def __init__(self, positions, arcs, start: int, goal: int,
                 scale: int = 1):
        self.positions = [(int(x), int(y)) for x, y in positions]
        self.arcs = [(int(u), int(v), int(c)) for u, v, c in arcs]
        self.start, self.goal, self.scale = int(start), int(goal), int(scale)
        n = len(self.positions)
        for u, v, c in self.arcs:
            if not (0 <= u < n and 0 <= v < n):
                raise ValueError(f"an arc ({u}, {v}) out of the nodes")
            if c < self.scale * self.distance(u, v):
                raise ValueError(f"the arc ({u}, {v}) costs {c}, below the "
                                 "scale times the distance of its ends")

    @property
    def n(self) -> int:
        return len(self.positions)

    def distance(self, u: int, v: int) -> int:
        """The Manhattan distance of the nodes u and v."""
        (a, b), (c, d) = self.positions[u], self.positions[v]
        return abs(a - c) + abs(b - d)

    def decode(self, state_id: int) -> int:
        """The node of a state of the trace."""
        return int(state_id)

    def __repr__(self):
        return f"Graph({self.n} nodes, {len(self.arcs)} arcs)"


INCREMENTAL = {
    "astar": "A* from scratch",
    "lpa": "LPA*",
    "dstarlite": "D* Lite",
    "hdlpa": "HD-LPA*",
    "hddstarlite": "HD-D* Lite",
}


class GraphReplanner:
    """A search on a :class:`Graph` or a :class:`Grid` kept between its
    solves: ``lpa`` (LPA*, from the start), ``dstarlite`` (D* Lite, from
    the robot), ``hdlpa`` and ``hddstarlite`` (the same with ``threads``
    workers, where threads can be started) repair the last search after the
    changes, each told to them as a typed modification (EdgeCostRaised,
    EdgeCostLowered, ...) by the DynamicGraph of PBeFS; ``astar`` runs A*
    from the robot from scratch at each :meth:`solve`. A graph changes by
    :meth:`set_cost` and :meth:`set_blocked`, a grid by :meth:`set_cell`
    (its cells are the nodes ``y * width + x``, its heuristic the distance
    with its moves, and a free cell may not get a cost below the least of
    the grid, for which it was made), and the robot moves by
    :meth:`move_to`. The trace of a solve holds its events, the right-hand
    sides set by the repair (``update``) included; the stats have the
    counters of the incremental searches too (``under``, ``rescans``,
    ``delta``, ``restarts``)."""

    def __init__(self, graph, algo: str = "lpa", threads: int = 4, *,
                 batch: int = 1, cap: int = 1 << 20, limit: int = 0,
                 events=None):
        if algo not in INCREMENTAL:
            raise ValueError(f"unknown incremental search {algo}")
        o = _options(algo, threads, batch=batch, cap=cap, limit=limit,
                     events=events)
        self.graph, self.algo, self.robot = graph, algo, graph.start
        self.name = INCREMENTAL[algo] + (
            f" ({threads} workers)" if algo.startswith("hd") else ""
        )
        if isinstance(graph, Grid):
            (sx, sy), (gx, gy) = graph.start, graph.goal
            self.robot = tuple(graph.start)
            make = (_core.GraphReplannerReal if graph.moves == 8
                    else _core.GraphReplanner)  # costs of sqrt(2) with 8
            self._r = make(graph.rows, sx, sy, gx, gy, graph.moves, o)
            return
        xs = [x for x, _ in graph.positions]
        ys = [y for _, y in graph.positions]
        tails, heads, costs = (list(t) for t in zip(*graph.arcs))
        self._r = _core.GraphReplanner(xs, ys, tails, heads, costs,
                                       graph.start, graph.goal, graph.scale,
                                       o)

    def solve(self) -> Result:
        """The shortest path as the graph is now, from the start (LPA*,
        HD-LPA*) or from the robot."""
        return _result(self.name, self.graph, self._r.solve())

    def set_cost(self, arc: int, cost: int) -> None:
        """Gives the arc of index ``arc`` of a graph the cost."""
        self._r.set_cost(int(arc), int(cost))

    def cost(self, arc: int) -> int:
        """The cost of the arc of a graph as it was set."""
        return self._r.cost(int(arc))

    def set_blocked(self, node: int, blocked: bool = True) -> None:
        """Blocks the node of a graph (its arcs are absent) or frees it."""
        self._r.set_blocked(int(node), bool(blocked))

    def set_cell(self, cell, cost: int) -> None:
        """Gives the cell (x, y) of a grid the cost (0 blocks it)."""
        x, y = cell
        self._r.set_cell(int(x), int(y), int(cost))

    def move_to(self, where) -> None:
        """Moves the robot to the node, or to the cell (x, y) of a grid;
        LPA* and HD-LPA* keep their start."""
        if isinstance(self.graph, Grid):
            x, y = where
            self._r.move_to(int(y) * self.graph.width + int(x))
            self.robot = (int(x), int(y))
            return
        self._r.move_to(int(where))
        self.robot = int(where)

    def __repr__(self):
        return f"GraphReplanner({self.name}, robot {self.robot})"


SCHEMES = {
    "sequential": "B&B",
    "shared": "shared queue",
    "distributed": "distributed",
    "stealing": "work stealing",
    "affinity": "affinity",
    "multiqueue": "multiqueue",
    "selfsplit": "self-splitting",
    "deterministic": "deterministic",
}

SELECTIONS = {
    "best_first": "best-first",
    "depth_first": "depth-first",
    "breadth_first": "breadth-first",
    "best_estimate": "best estimate",
    "plunging": "plunging",
}


@dataclass
class Knapsack:
    """A 0-1 knapsack: the profits and weights of its items, sorted by
    decreasing ratio of profit to weight as the Branch-and-Bound of PBeFS
    wants them (``order[i]`` is the index, in the data given, of the item
    i), and the capacity. A node of its tree fixes the first k items, and
    its id in a trace is its index in the binary tree of the decisions: 1
    for the root, and ``2 * i + x`` for the child of i that leaves out
    (x = 0) or takes (x = 1) the next item."""

    profits: list
    weights: list
    capacity: int
    order: list = field(default_factory=list)

    @classmethod
    def of(cls, profits, weights, capacity) -> "Knapsack":
        """The knapsack of the items given in any order."""
        idx = sorted(range(len(profits)),
                     key=lambda i: (-profits[i] / weights[i], i))
        return cls([int(profits[i]) for i in idx],
                   [int(weights[i]) for i in idx], int(capacity), idx)

    @classmethod
    def random(cls, n: int = 14, seed: int = 1, low: int = 10,
               high: int = 100, correlation: int = 0) -> "Knapsack":
        """n items of weights drawn in [low, high] and profits drawn in it
        too (``correlation`` 0), close to the weight (1, weakly
        correlated) or the weight plus a tenth of high (2, strongly
        correlated), as the classes of Pisinger, whose trees grow in this
        order; the capacity half the total weight."""
        import random as _random

        r = _random.Random(seed)
        w = [r.randint(low, high) for _ in range(n)]
        if correlation == 0:
            p = [r.randint(low, high) for _ in range(n)]
        elif correlation == 1:
            p = [max(1, x - high // 10 + r.randint(0, high // 5))
                 for x in w]
        else:
            p = [x + high // 10 for x in w]
        return cls.of(p, w, sum(w) // 2)

    def optimum(self) -> int:
        """The optimal value, by the dynamic program on the capacity."""
        best = [0] * (self.capacity + 1)
        for p, w in zip(self.profits, self.weights):
            for c in range(self.capacity, w - 1, -1):
                best[c] = max(best[c], best[c - w] + p)
        return best[self.capacity]

    def __len__(self):
        return len(self.profits)


@dataclass
class BBResult:
    """The result of a Branch-and-Bound of a :class:`Knapsack`: the status,
    the value of the incumbent and its items (``x[i]`` is 1 if the item i
    is taken), the bound, the counters (``evaluated``, ``branched``,
    ``pruned_evaluated``, ``evaluated_by``, ...) and the trace, whose
    events ``evaluate``, ``branch``, ``prune`` and ``solution`` hold the
    nodes of the tree by their ids [see Knapsack]; after a repair of a
    :class:`KnapsackReplanner`, also its counters (``repair``) and the ids
    and kinds of the leaves of the tree it keeps."""

    name: str
    knapsack: Knapsack
    status: str
    value: float
    bound: float
    x: list
    stats: dict
    trace: Trace
    repair: dict = field(default_factory=dict)
    leaves: list = field(default_factory=list)
    leaf_kinds: list = field(default_factory=list)


def _bb_options(scheme, selection, threads, locality, cap, limit, events):
    if scheme not in SCHEMES:
        raise ValueError(f"unknown scheme {scheme}")
    if selection not in SELECTIONS:
        raise ValueError(f"unknown selection {selection}")
    o = _options(scheme, threads, cap=cap, limit=limit, events=events)
    o.selection, o.locality = selection, float(locality)
    return o


def _bb_name(scheme, selection, threads, locality) -> str:
    if scheme == "sequential":
        name = f"B&B {SELECTIONS[selection]}"
    else:
        name = f"{SCHEMES[scheme]}, p = {threads}"
    return name + (", locality" if locality else "")


def _bb_result(name, kp, r) -> BBResult:
    trace = Trace(dict(r["events"]), int(r["workers"]), int(r["dropped"]))
    return BBResult(name, kp, r["status"], float(r["value"]),
                    float(r["bound"]), [int(t) for t in r["x"]],
                    dict(r["stats"]), trace, dict(r.get("repair", {})),
                    [int(i) for i in r.get("leaves", [])],
                    [int(k) for k in r.get("leaf_kinds", [])])


def branch_and_bound(kp: Knapsack, scheme: str = "sequential",
                     selection: str = "best_first", *, threads: int = 1,
                     locality: float = 0.0, explicit_children: bool = False,
                     cap: int = 1 << 20, limit: int = 0,
                     events=None) -> BBResult:
    """The Branch-and-Bound of PBeFS on the knapsack, by the scheme (a key
    of :data:`SCHEMES`; the parallel ones on ``threads`` workers, where
    threads can be started) and the selection of the open nodes (a key of
    :data:`SELECTIONS`); with ``locality`` > 0, the selection by locality
    of PBeFS within that part of the gap (``sequential``, ``shared`` and
    ``affinity``); with ``explicit_children``, the children get their own
    bounds when generated, and an item that does not fit gives a child
    found infeasible."""
    o = _bb_options(scheme, selection, threads, locality, cap, limit, events)
    r = _core.run_knapsack(kp.profits, kp.weights, kp.capacity,
                           bool(explicit_children), o)
    return _bb_result(_bb_name(scheme, selection, threads, locality), kp, r)


class KnapsackReplanner:
    """The incremental Branch-and-Bound of PBeFS on a :class:`Knapsack`
    whose capacity and profits change between its solves: the first
    :meth:`solve` searches from the root, and each of the next ones
    repairs the tree it keeps by the typed modifications that the changes
    tell it (a capacity lowered restricts the region, a capacity raised
    enlarges it, a profit changes the objective) and searches only the
    subtrees that the repair reopens; :meth:`scratch` searches the data of
    now from the root with the same scheme, to compare with it. A larger
    capacity needs ``explicit_children``, the default here."""

    def __init__(self, kp: Knapsack, scheme: str = "sequential",
                 selection: str = "best_first", *, threads: int = 1,
                 explicit_children: bool = True, cap: int = 1 << 20,
                 limit: int = 0, events=None):
        o = _bb_options(scheme, selection, threads, 0.0, cap, limit, events)
        self.knapsack = Knapsack(list(kp.profits), list(kp.weights),
                                 kp.capacity, list(kp.order))
        self.name = "incremental " + _bb_name(scheme, selection, threads, 0)
        self._scratch = _bb_name(scheme, selection, threads, 0) + \
            " from scratch"
        self._r = _core.KnapsackReplanner(kp.profits, kp.weights,
                                          kp.capacity,
                                          bool(explicit_children), o)

    def solve(self) -> BBResult:
        """The optimum of the data of now, repairing the last search."""
        return _bb_result(self.name, self._now(), self._r.solve())

    def scratch(self) -> BBResult:
        """The optimum of the data of now, searched from the root."""
        return _bb_result(self._scratch, self._now(), self._r.scratch())

    def set_capacity(self, capacity: int) -> None:
        self._r.set_capacity(int(capacity))
        self.knapsack.capacity = int(capacity)

    def set_profit(self, item: int, profit: int) -> None:
        """Gives the item (in the sorted order) the profit, which must be
        in its :meth:`profit_range`, so that the items stay sorted."""
        self._r.set_profit(int(item), int(profit))
        self.knapsack.profits[int(item)] = int(profit)

    def profit_range(self, item: int) -> tuple:
        return tuple(self._r.profit_range(int(item)))

    def optimum(self) -> int:
        return int(self._r.optimum())

    def _now(self) -> Knapsack:
        return Knapsack(list(self.knapsack.profits),
                        list(self.knapsack.weights), self.knapsack.capacity,
                        list(self.knapsack.order))

    def __repr__(self):
        return f"KnapsackReplanner({self.name})"


#: the faces of the cube, in the order of the operators (3 f + t)
CUBE_FACES = "URFDLB"

#: the heuristics of the cube: the table of the 8 corners alone, or its
#: maximum with the tables of two sets of k edges (the number paired with
#: the corners alone is the smallest set, built with them at no cost)
CUBE_HEURISTICS = {
    "corners": ("corners", 4),
    "corners + 4 edges": ("korf", 4),
    "corners + 5 edges": ("korf", 5),
    "corners + 6 edges": ("korf", 6),
}

#: the encodings of the tables: 4 or 8 bits per entry, the residues mod 3
#: (1.6 bits), and 4 bits for the least of 2 or 4 consecutive ranks
CUBE_ENCODINGS = ("nibble", "byte", "mod3", "min2", "min4")


def move_name(m: int) -> str:
    """The name of the operator m: the face and ``""``, ``"2"`` or ``"'"``
    for the quarter turn clockwise, the half turn, the quarter turn
    counterclockwise."""
    return CUBE_FACES[m // 3] + ("", "2", "'")[m % 3]


@dataclass(frozen=True)
class Cube:
    """A state of Rubik's cube: 3 c + o at the corner positions and 2 e + o
    at the edge positions, in the order of Kociemba [see RubiksCube.h]."""

    values: tuple = tuple(range(0, 24, 3)) + tuple(range(0, 24, 2))

    @classmethod
    def solved(cls) -> "Cube":
        return cls()

    @classmethod
    def scramble(cls, text: str) -> "Cube":
        """The solved cube after the moves of text (e.g. ``"R U2 F'"``)."""
        return cls().apply(parse_moves(text))

    @classmethod
    def random_walk(cls, moves: int, seed: int) -> "Cube":
        """The solved cube after random moves, the same for a seed."""
        return cls(tuple(_core.rubik_walk(moves, seed)))

    def apply(self, moves) -> "Cube":
        """The cube after the operators moves."""
        return Cube(tuple(_core.rubik_apply(list(self.values), list(moves))))

    def is_solved(self) -> bool:
        return self == Cube()


def parse_moves(text: str) -> list:
    """The operators of the moves of text."""
    return list(_core.rubik_parse(text))


@dataclass
class CubeResult:
    """A search of the cube: the heuristic and the encoding of its tables,
    their bytes, the heuristic of the start, the cost, the moves found,
    the iterations (bound, expanded, generated) of IDA*, or the expansions
    of each worker of PIDA*, and the heuristic on each cube along the
    moves found, from the start to the solved cube."""

    name: str
    heuristic: str
    encoding: str
    bytes: int
    h0: int
    cost: int
    moves: list
    expanded: int
    generated: int
    iterations: list = field(default_factory=list)
    expanded_by: list = field(default_factory=list)
    path_h: list = field(default_factory=list)


def _cube_args(heuristic):
    if heuristic not in CUBE_HEURISTICS:
        raise ValueError(f"unknown heuristic {heuristic}")
    return CUBE_HEURISTICS[heuristic]


def solve_cube(cube: Cube, heuristic: str = "corners + 6 edges",
               encoding: str = "nibble", algo: str = "ida",
               threads: int = 1, cache: str = "", bound: int = 20
               ) -> CubeResult:
    """Solves the cube by IDA* (``ida``, each iteration a bounded
    depth-first search, as the iterations of PDBBench count them) or by
    PIDA* (``pida``) on threads workers, with the pattern databases of
    heuristic stored as encoding; the tables are built at the first use,
    on threads workers (or read from the directory cache), and kept."""
    if not HAS_RUBIK:
        raise RuntimeError("the pattern databases of the cube are not "
                           "built in WebAssembly: replay a recorded "
                           "trace")
    h, k = _cube_args(heuristic)
    r = _core.rubik_solve(list(cube.values), h, k, encoding, algo,
                          max(1, threads), cache, bound)
    name = heuristic if algo == "ida" else f"PIDA* ({threads} workers)"
    moves = list(r["moves"])
    path = [cube]
    for m in moves:
        path.append(path[-1].apply([m]))
    path_h = list(_core.rubik_heuristics([list(c.values) for c in path], h,
                                         k, encoding, max(1, threads), cache))
    return CubeResult(name, heuristic, encoding, int(r["bytes"]),
                      int(r["h0"]), int(r["cost"]), moves,
                      int(r["expanded"]), int(r["generated"]),
                      [tuple(x) for x in r["iterations"]]
                      if algo == "ida" else [],
                      list(r.get("expanded_by", [])), path_h)


def cube_tables(heuristic: str = "corners + 6 edges",
                encoding: str = "nibble", threads: int = 1,
                cache: str = "") -> list:
    """The tables of heuristic stored as encoding: for each, its group (0
    the corners, 1 the edges), its objects, entries and bytes, and the
    histogram of its values, with their mean."""
    if not HAS_RUBIK:
        raise RuntimeError("the pattern databases of the cube are not "
                           "built in WebAssembly")
    h, k = _cube_args(heuristic)
    out = []
    for t in _core.rubik_table_info(k, h, encoding, max(1, threads), cache):
        hist = list(t["histogram"])
        n = sum(hist)
        out.append({"group": int(t["group"]), "objects": int(t["objects"]),
                    "entries": int(t["entries"]), "bytes": int(t["bytes"]),
                    "histogram": hist,
                    "mean": sum(v * c for v, c in enumerate(hist)) / n})
    return out
