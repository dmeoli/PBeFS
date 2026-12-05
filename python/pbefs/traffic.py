"""A city with traffic: the incremental searches of PBeFS keep the shortest
route of a car while the traffic raises and lowers the costs of the roads,
against A* from scratch, drawn as the views of :mod:`pbefs.gridviews`.

    City            the streets of a city as a Graph, avenues faster than
                    the streets, a few blocks without a road
    traffic_day     the traffic changes a road at a time and every search
                    finds the route again (the car still or driving)
    TrafficDay      the changes of a day, with the result of each search
    traffic_player  the day replayed change by change, a panel per search
    traffic_console buttons that slow down the route, slow down another
                    road or clear a jam, and the searches that follow

A change of the cost of a road reaches each search as a typed modification
of the DynamicGraph of PBeFS (EdgeCostRaised or EdgeCostLowered). A road
slowed down off the route changes no distance that the route depends on,
and LPA* expands almost nothing; on the route, LPA* repairs the nodes whose
distance from the start has grown; a road cleared repairs the nodes whose
distance falls. A* from scratch expands the region between the start and
the goal again at every change. The colors follow :mod:`pbefs.palette`:
the panels side by side take the primary and its complement (the
incremental search violet, A* from scratch ochre), the levels of the
traffic a scale, the bars stacked a scale, the route the gold cased in the
ink.
"""

from __future__ import annotations

import json
import random
from dataclasses import dataclass, field

from . import EVENT_KINDS, Graph, GraphReplanner
from . import palette as pal
from .gridviews import _bar_rows, _footer, _path, _text
from .widgets import Player, _MODE, colors, incremental_colors, svg_page

EXPAND = EVENT_KINDS.index("expand")
UPDATE = EVENT_KINDS.index("update")

#: the factor of the cost of a road at each level of the traffic
FACTORS = (1, 2, 3, 5)
#: the names of the levels of the traffic
LEVELS = ("free", "slow", "jam", "standstill")
#: the kinds of a change of the traffic [see TrafficTick.kind]
KINDS = ("raised on the route", "raised elsewhere", "lowered on the route",
         "lowered elsewhere")


@dataclass
class City:
    """The streets of a city on a lattice of ``width`` by ``height``
    crossings: a road joins two adjacent crossings in both directions
    (two arcs), the avenues (every ``avenue``-th row and column) cost 6 per
    block and the streets 10, so that the heuristic, the Manhattan distance
    times 6, is consistent; ``roads[k]`` is (u, v, the arc u to v, the arc v
    to u, the cost without traffic)."""

    graph: Graph
    width: int
    height: int
    roads: list

    @classmethod
    def generate(cls, width: int = 14, height: int = 9, avenue: int = 4,
                 parks: float = 0.06, seed: int = 1) -> "City":
        """A city whose roads are those of the lattice but a fraction
        ``parks`` of them, drawn at random and never cutting the city in
        two, from the bottom-left to the top-right crossing."""
        rnd = random.Random(seed)
        node = lambda x, y: y * width + x  # noqa: E731
        cand = []
        for y in range(height):
            for x in range(width):
                if x + 1 < width:
                    cand.append((node(x, y), node(x + 1, y),
                                 6 if y % avenue == 0 else 10))
                if y + 1 < height:
                    cand.append((node(x, y), node(x, y + 1),
                                 6 if x % avenue == 0 else 10))
        keep = set(range(len(cand)))
        for k in rnd.sample(range(len(cand)), int(parks * len(cand))):
            keep.discard(k)
            if not _connected(width * height, [cand[i] for i in keep]):
                keep.add(k)
        positions = [(x, y) for y in range(height) for x in range(width)]
        arcs, roads = [], []
        for i in sorted(keep):
            u, v, c = cand[i]
            roads.append((u, v, len(arcs), len(arcs) + 1, c))
            arcs += [(u, v, c), (v, u, c)]
        graph = Graph(positions, arcs, node(0, height - 1),
                      node(width - 1, 0), 6)
        return cls(graph, width, height, roads)

    def road_on(self, path, k: int) -> bool:
        """True if the road k is on the path (a list of nodes)."""
        u, v = self.roads[k][:2]
        return any({a, b} == {u, v} for a, b in zip(path, path[1:]))


def _connected(n, edges) -> bool:
    adj = [[] for _ in range(n)]
    for u, v, _ in edges:
        adj[u].append(v)
        adj[v].append(u)
    seen, todo = {0}, [0]
    while todo:
        for v in adj[todo.pop()]:
            if v not in seen:
                seen.add(v)
                todo.append(v)
    return len(seen) == n


@dataclass
class TrafficTick:
    """A change of the traffic and what followed: the road changed (None
    before the first change), its levels before and after, whether it was
    on the route, the levels of all the roads after it, the car, and for
    each search the expansions, the nodes it updated (whose right-hand
    side it set), the cost and the route of its solve."""

    road: int | None
    before: int
    after: int
    on_route: bool
    levels: list
    car: int
    expanded: list
    updated: list
    cost: list
    paths: list

    @property
    def kind(self) -> str:
        """``start``, ``raised on the route``, ``raised elsewhere``,
        ``lowered on the route`` or ``lowered elsewhere``."""
        if self.road is None:
            return "start"
        way = "raised" if self.after > self.before else "lowered"
        return f"{way} {'on the route' if self.on_route else 'elsewhere'}"


@dataclass
class TrafficDay:
    """A day of traffic in a city [see traffic_day()]: the names of the
    searches, whether the car drove, and the ticks."""

    city: City
    names: list
    drive: bool
    ticks: list = field(default_factory=list)

    def totals(self) -> list:
        """The expansions of each search after the first solve."""
        return [sum(len(t.expanded[k]) for t in self.ticks[1:])
                for k in range(len(self.names))]

    def agree(self) -> bool:
        """True if at every tick all the searches found the same cost."""
        return all(max(t.cost) - min(t.cost) < 1e-9 for t in self.ticks)

    def by_kind(self) -> dict:
        """For each kind of change that happened (in the order of KINDS),
        the number of changes and the mean expansions of each search."""
        out = {}
        for t in self.ticks[1:]:
            n, s = out.get(t.kind, (0, [0] * len(self.names)))
            out[t.kind] = (n + 1, [a + len(e) for a, e in zip(s,
                                                              t.expanded)])
        return {k: (out[k][0], [x / out[k][0] for x in out[k][1]])
                for k in KINDS if k in out}

    def to_json(self) -> str:
        """The day as JSON, to replay it where it cannot be run (e.g., the
        searches with threads in the browser)."""
        c = self.city
        return json.dumps({
            "city": {"positions": c.graph.positions, "arcs": c.graph.arcs,
                     "start": c.graph.start, "goal": c.graph.goal,
                     "scale": c.graph.scale, "width": c.width,
                     "height": c.height, "roads": c.roads},
            "names": self.names, "drive": self.drive,
            "ticks": [t.__dict__ for t in self.ticks],
        })

    @classmethod
    def from_json(cls, text: str) -> "TrafficDay":
        d = json.loads(text)
        cd = d["city"]
        g = Graph(cd["positions"], cd["arcs"], cd["start"], cd["goal"],
                  cd["scale"])
        city = City(g, cd["width"], cd["height"],
                    [tuple(r) for r in cd["roads"]])
        day = cls(city, d["names"], d["drive"])
        day.ticks = [TrafficTick(**t) for t in d["ticks"]]
        return day


def _nodes_of(result, kind):
    """The nodes of the events of a kind, each once, in the order of their
    first event."""
    t = result.trace
    seen, out = set(), []
    for i in t["id"][t["kind"] == kind].tolist():
        if i not in seen:
            seen.add(i)
            out.append(i)
    return out


class _Traffic:
    """The searches on a city and the traffic that changes it: step(kind)
    changes a road (``raise_on``, ``raise_off`` or ``lower``) and solves
    again with each search."""

    def __init__(self, city, algos, threads, drive, seed):
        self.city, self.drive = city, drive
        self.reps = [GraphReplanner(city.graph, a, threads,
                                    events=["expand", "update"])
                     for a in algos]
        self.levels = [0] * len(city.roads)
        self.rnd = random.Random(seed)
        self.car, self.route = city.graph.start, []

    def _pick(self, want):
        roads = [k for k in range(len(self.levels)) if want(k)]
        return self.rnd.choice(roads) if roads else None

    def step(self, kind=None) -> TrafficTick:
        road, before, after, on = None, 0, 0, False
        if kind is not None:
            on_route = lambda k: self.city.road_on(self.route, k)  # noqa
            if kind == "lower":
                road = self._pick(lambda k: self.levels[k] > 0)
            if road is None and kind in ("raise_on", "lower"):
                road = self._pick(lambda k: self.levels[k] < 3
                                  and on_route(k))
                kind = "raise_on"
            if road is None:
                road = self._pick(lambda k: self.levels[k] < 3
                                  and not on_route(k))
                kind = "raise_off"
            before = self.levels[road]
            after = {"raise_on": min(3, before + 2),
                     "raise_off": min(3, before + 1), "lower": 0}[kind]
            on = on_route(road)
            self.levels[road] = after
            _, _, ab, ba, c = self.city.roads[road]
            for r in self.reps:
                r.set_cost(ab, c * FACTORS[after])
                r.set_cost(ba, c * FACTORS[after])
        res = [r.solve() for r in self.reps]
        self.route = list(res[0].path)
        tick = TrafficTick(
            road, before, after, on, list(self.levels), self.car,
            [_nodes_of(x, EXPAND) for x in res],
            [_nodes_of(x, UPDATE) for x in res],
            [x.cost if x.solved else float("inf") for x in res],
            [list(x.path) for x in res],
        )
        if self.drive and len(self.route) > 1:
            self.car = self.route[1]
            for r in self.reps:
                r.move_to(self.car)
        return tick


def traffic_day(city: City, algos=("lpa", "astar"), ticks: int = 40,
                seed: int = 1, drive: bool = False, threads: int = 4,
                mix=(3, 4, 3)) -> TrafficDay:
    """A day of traffic: after a first solve, ``ticks`` changes of a road
    each, drawn with the weights ``mix`` among a road of the route slowed
    down by 2 levels, another road slowed down by 1 and a jam cleared; at
    each change every search of ``algos`` (keys of
    :data:`pbefs.INCREMENTAL`) finds the route again. With ``drive`` the car
    moves a crossing along the route of the first search after each solve,
    until it arrives, and the searches must move with it (``dstarlite``,
    ``hddstarlite``, ``astar``); otherwise the route is always from the
    start (``lpa``, ``hdlpa``, ``astar``)."""
    moving = {"dstarlite", "hddstarlite", "astar"}
    fixed = {"lpa", "hdlpa", "astar"}
    if not set(algos) <= (moving if drive else fixed):
        raise ValueError("a driving car needs dstarlite, hddstarlite or "
                         "astar; a car still, lpa, hdlpa or astar")
    t = _Traffic(city, algos, threads, drive, seed)
    day = TrafficDay(city, [r.name for r in t.reps], drive)
    day.ticks.append(t.step())
    kinds = ("raise_on", "raise_off", "lower")
    for _ in range(ticks):
        if drive and t.car == city.graph.goal:
            break
        day.ticks.append(t.step(t.rnd.choices(kinds, mix)[0]))
    return day


def _tint(c, k, p):
    return pal.rgb2hex(pal.mix(pal.hex2rgb(c), pal.pct(k),
                               pal.hex2rgb(p["canvas"])))


def level_colors(mode: str = "light") -> list:
    """The color of each level of the traffic, a scale of the ink from a
    pale tint for a free road to the ink for a road at a standstill, so that
    the colors of the searches and the gold of the route stand out on
    it."""
    p = pal.palette(mode=mode)
    return [p["ink-t4"], p["ink-t2"], p["ink-t1"], p["ink"]]


#: what a kind of change asks of an incremental search
_MEANING = {
    "raised on the route": "the route is slower: an incremental search "
                           "repairs the crossings whose distance has grown",
    "raised elsewhere": "a road off the route is slower: no distance that "
                        "the route needs changes",
    "lowered on the route": "the route is faster: an incremental search "
                            "lowers the distances that the road shortens",
    "lowered elsewhere": "a road off the route is faster: an incremental "
                         "search lowers the distances it shortens, if any",
}


def traffic_svg(day: TrafficDay, j: int) -> str:
    """Tick j of the day (the summary after the last one): a panel per
    search over the whole width, the roads in the color of their traffic,
    the road just changed marked by a + or a -, the crossings expanded at
    that tick in the color of the search and those it updated but did not
    expand (it set their right-hand side) in a tint of it, the route in gold; under the panels the expansions of
    the tick and so far, and a bar per search of its expansions so far (the
    bars stacked, a scale); under them the change and what it asks of an
    incremental search, and on the summary, in the same rows, the mean
    expansions of each search for each kind of change."""
    p = colors()
    mode = _MODE["mode"]
    c, n = day.city, len(day.names)
    last = len(day.ticks) - 1
    summary = j > last
    t = day.ticks[min(j, last)]
    W, col = 960, 960 / n
    size = min((col - 24) / c.width, 300 / c.height)
    pw, ph = size * c.width, size * c.height
    hues = incremental_colors(day.names, mode)
    bars = pal.stacked(n, mode)
    lev = level_colors(mode)
    pos = c.graph.positions
    upto = day.ticks[1: min(j, last) + 1]
    sofar = [sum(len(u.expanded[k]) for u in upto) for k in range(n)]
    out = []
    for k in range(n):
        x0, y0 = k * col + (col - pw) / 2, 44
        _text(out, p, k * col + col / 2, 30, day.names[k], 20,
              weight="bold")

        def xy(v, x0=x0, y0=y0):
            x, y = pos[v]
            return x0 + (x + 0.5) * size, y0 + (y + 0.5) * size

        for r, (u, v, _, _, _) in enumerate(c.roads):
            (ax, ay), (bx, by) = xy(u), xy(v)
            out.append(f'<line x1="{ax:.1f}" y1="{ay:.1f}" x2="{bx:.1f}" '
                       f'y2="{by:.1f}" stroke="{lev[t.levels[r]]}" '
                       f'stroke-width="{size * 0.3:.1f}" '
                       f'stroke-linecap="round"/>')
        if not summary:
            ex, up = set(t.expanded[k]), set(t.updated[k]) - set(
                t.expanded[k])
            for nodes, fill in ((up, _tint(hues[k], 3, p)), (ex, hues[k])):
                for v in nodes:
                    cx, cy = xy(v)
                    out.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" '
                               f'r="{size * 0.27:.1f}" fill="{fill}" '
                               f'stroke="{p["ink"]}" stroke-width="1"/>')
        path = t.paths[k]
        if len(path) > 1:
            out.append(_path(None, [pos[v] for v in path], size, x0, y0,
                             p["gold"], max(1.5, size * 0.16)))
        if t.road is not None and not summary:
            u, v = c.roads[t.road][:2]
            (ax, ay), (bx, by) = xy(u), xy(v)
            mx, my = (ax + bx) / 2, (ay + by) / 2
            sign = "+" if t.after > t.before else "−"
            out.append(f'<circle cx="{mx:.1f}" cy="{my:.1f}" '
                       f'r="{size * 0.42:.1f}" fill="{p["canvas"]}" '
                       f'stroke="{p["ink"]}" stroke-width="2"/>')
            _text(out, p, mx, my + size * 0.22, sign, round(size * 0.7),
                  weight="bold")
        marks = [(c.graph.start, "S"), (c.graph.goal, "G")]
        if day.drive:
            marks.append((c.graph.goal if summary else t.car, "C"))
        for v, label in marks:
            cx, cy = xy(v)
            out.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" '
                       f'r="{size * 0.42:.1f}" fill="{p["ink"]}"/>')
            _text(out, p, cx, cy + size * 0.17, label, round(size * 0.5),
                  fill=p["canvas"])
        y = y0 + ph + 26
        if summary:
            _text(out, p, k * col + col / 2, y,
                  f"{sofar[k]} expansions in {last} changes")
            _text(out, p, k * col + col / 2, y + 22,
                  f"route cost {t.cost[k]:.4g}", fill=p["muted"])
        else:
            _text(out, p, k * col + col / 2, y,
                  f"this change: expanded {len(t.expanded[k])}, updated "
                  f"{len(set(t.updated[k]) - set(t.expanded[k]))}")
            _text(out, p, k * col + col / 2, y + 22,
                  f"so far {sofar[k]}, route cost {t.cost[k]:.4g}",
                  fill=p["muted"])
    y0 = 44 + ph + 74
    top = max(1, max(day.totals()))
    y = _bar_rows(out, p, day.names, sofar, bars, top, y0)
    legend = [(f"traffic {LEVELS[i]}", lev[i]) for i in range(4)]
    legend += [(f"expanded by {day.names[k]}", hues[k]) for k in range(n)]
    legend += [("updated, not expanded", _tint(hues[0], 3, p)),
               ("route", p["gold"])]
    # two lines of text in every frame: the change and what it asks of an
    # incremental search, or on the summary the means by kind of change
    if summary:
        parts = [f"{kind} {' / '.join(f'{x:.1f}' for x in mean)}"
                 for kind, (m, mean) in day.by_kind().items()]
        info = [f"mean expansions of {' / '.join(day.names)} when the "
                "cost of a road is " + ", ".join(parts[:2]),
                ", ".join(parts[2:])]
        tot = day.totals()
        line = f"{last} changes, " + ", ".join(
            f"{day.names[k]} {tot[k]}" for k in range(n)) + " expansions"
        if n == 2 and tot[0]:
            line += f" ({day.names[1]} {tot[1] / tot[0]:.1f} times as many)"
    else:
        if t.road is None:
            info = ["the first route, before any change of the traffic",
                    "every search starts from nothing"]
        else:
            base = c.roads[t.road][4]
            info = [f"a road {t.kind.split(' ', 1)[1]} goes from "
                    f"{LEVELS[t.before]} to {LEVELS[t.after]} (cost "
                    f"{base * FACTORS[t.before]} to "
                    f"{base * FACTORS[t.after]})", _MEANING[t.kind]]
        line = f"change {j} of {last}"
    h = _footer(out, p, legend, y + 22, W, info, line)
    return svg_page("".join(out), W, h, W)


def traffic_player(day: TrafficDay, speed: float = 1.5):
    """The day change by change, a frame per change and a last frame with
    the mean expansions per kind of change [see traffic_svg()]."""
    return Player(list(range(len(day.ticks) + 1)),
                  lambda player, j: traffic_svg(day, j), speed)


def traffic_console(city: City, algos=("lpa", "astar"), threads: int = 4,
                    seed: int = 1):
    """Three buttons that slow down a road of the route, slow down another
    road or clear a jam; after each change every search of ``algos``
    (``lpa``, ``hdlpa``, ``astar``) finds the route again, LPA* repairing
    its last search, and the view shows what each expanded for that change
    and the mean expansions so far for each kind of change."""
    import ipywidgets as w

    t = _Traffic(city, algos, threads, False, seed)
    day = TrafficDay(city, [r.name for r in t.reps], False)
    view, table = w.HTML(), w.HTML()

    def show(kind):
        day.ticks.append(t.step(kind))
        view.value = traffic_svg(day, len(day.ticks) - 1)
        table.value = "<br>".join(
            f"{k}, {m} changes: " + ", ".join(
                f"{day.names[i]} {mean[i]:.1f}" for i in range(len(algos)))
            for k, (m, mean) in day.by_kind().items())

    buttons = []
    for label, kind in (("slow down the route", "raise_on"),
                        ("slow down another road", "raise_off"),
                        ("clear a jam", "lower")):
        b = w.Button(description=label, layout=w.Layout(width="auto"))
        b.on_click(lambda _, kind=kind: show(kind))
        buttons.append(b)
    show(None)
    return w.VBox([w.HBox(buttons), table, view])
