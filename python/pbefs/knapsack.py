"""The Branch-and-Bound of a 0-1 knapsack, drawn: the tree of the nodes
evaluated by each search, the selections side by side, the workers of a
parallel scheme, and the incremental search after the changes of the data
against the search from scratch.

    tree_layout         the places of the nodes of a tree, by their ids
    bnb_svg             frame j of a race of searches, a panel per search
    bnb_player          the race replayed node by node
    results_to_json     the results of searches as JSON, to replay them
    results_from_json   ... where they cannot be run
    KnapsackDay         the changes of the data, with the incremental search
                        and the one from scratch after each
    knapsack_day        a day of random changes of capacity and profits
    day_svg             change j of a day, the two searches side by side
    day_player          the day replayed change by change
    knapsack_console    buttons that change the data, and the two searches

A node is drawn by its id [see pbefs.Knapsack]: its depth is the number of
the items it fixes, the child that takes the next item on the left and the
one that leaves it out on the right. A node evaluated and branched is a
disk, one pruned by its bound a ring, one found infeasible a cross; the
path of the incumbent is gold, cased in the ink. The colors follow
:mod:`pbefs.palette`: the searches side by side, and the workers of a
search, take the primary and its complement in turn; in the incremental
view the incremental search is the primary and the one from scratch the
complement; the bars, stacked, a scale.
"""

from __future__ import annotations

import json
import random
from dataclasses import dataclass, field

import numpy as np

from . import EVENT_KINDS, BBResult, Knapsack, KnapsackReplanner, Trace
from . import palette as pal
from .gridviews import _legend, _path, _text
from .widgets import Player, _MODE, colors, family_colors, svg_page

EVALUATE = EVENT_KINDS.index("evaluate")
BRANCH = EVENT_KINDS.index("branch")
PRUNE = EVENT_KINDS.index("prune")
SOLUTION = EVENT_KINDS.index("solution")


def _depth(i: int) -> int:
    return i.bit_length() - 1


def tree_layout(ids) -> dict:
    """The place (x, d) of each node of ids and of its ancestors: d its
    depth, x in [0, 1) such that the leaves of the tree they make are in
    the order of the tree (the child that takes the item first) at equal
    spaces, and a node is in the middle of its children."""
    nodes = set()
    for i in ids:
        while i >= 1 and i not in nodes:
            nodes.add(i)
            i //= 2
    kids = {i: [c for c in (2 * i + 1, 2 * i) if c in nodes] for i in nodes}
    place, leaves = {}, []

    def visit(i):
        if not kids[i]:
            leaves.append(i)
            place[i] = float(len(leaves) - 1)
            return place[i]
        xs = [visit(c) for c in kids[i]]
        place[i] = sum(xs) / len(xs)
        return place[i]

    if 1 in nodes:
        visit(1)
    n = max(1, len(leaves))
    return {i: ((x + 0.5) / n, _depth(i)) for i, x in place.items()}


@dataclass
class _Tree:
    """The nodes of a search in the order of their evaluations: id, worker
    and fate ("branched", "pruned", "infeasible" or "leaf"), and the
    incumbent value after each."""

    ids: list = field(default_factory=list)
    workers: list = field(default_factory=list)
    fates: list = field(default_factory=list)
    best: list = field(default_factory=list)


def _tree(trace: Trace) -> _Tree:
    a = trace.arrays
    t, last = _Tree(), {}
    best = 0.0
    for k in range(len(trace)):
        kind, w = int(a["kind"][k]), int(a["worker"][k])
        if kind == EVALUATE:
            infeasible = abs(float(a["g"][k])) >= 1e17
            last[w] = len(t.ids)
            t.ids.append(int(a["id"][k]))
            t.workers.append(w)
            t.fates.append("infeasible" if infeasible else "leaf")
            t.best.append(best)
        elif kind == BRANCH and w in last:
            t.fates[last[w]] = "branched"
        elif kind == PRUNE and w in last and \
                int(a["other"][k]) == _depth(t.ids[last[w]]) and \
                t.fates[last[w]] == "leaf":
            t.fates[last[w]] = "pruned"
            del last[w]
        elif kind == SOLUTION:
            best = max(best, abs(float(a["g"][k])))
            if t.best:
                t.best[-1] = best
    return t


def _incumbent_path(kp: Knapsack, x) -> list:
    """The ids from the root to the leaf of the decisions x."""
    path, i = [1], 1
    for t in x[: len(kp)]:
        i = 2 * i + int(t)
        path.append(i)
    return path


def _panel(out, p, lay, nodes, x0, y0, pw, dy, r, fill_of, gold=(),
           skeleton=False):
    """Draws the edges and the nodes (id, fate) of a tree at its layout,
    the path gold over a casing of the ink; with skeleton, the edges of
    the whole layout, i.e., of the ancestors too."""
    def xy(i):
        x, d = lay[i]
        return x0 + x * pw, y0 + d * dy

    seen = set(lay) if skeleton else {i for i, _ in nodes}
    for i in seen:
        if i > 1 and i // 2 in lay:
            (ax, ay), (bx, by) = xy(i // 2), xy(i)
            out.append(f'<line x1="{ax:.1f}" y1="{ay:.1f}" x2="{bx:.1f}" '
                       f'y2="{by:.1f}" stroke="{p["ink-t6"]}" '
                       f'stroke-width="1.2"/>')
    pts = [xy(i) for i in gold if i in lay]
    if len(pts) > 1:
        out.append(_path(None, pts, 1, -0.5, -0.5, p["gold"],
                         max(2.0, r * 0.6)))
    for i, fate in nodes:
        cx, cy = xy(i)
        c = fill_of(i)
        if fate == "infeasible":
            d = r * 0.7
            out.append(f'<path d="M{cx - d:.1f},{cy - d:.1f}L{cx + d:.1f},'
                       f'{cy + d:.1f}M{cx - d:.1f},{cy + d:.1f}L{cx + d:.1f},'
                       f'{cy - d:.1f}" stroke="{p["muted"]}" '
                       f'stroke-width="1.6"/>')
        elif fate == "pruned":
            out.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.1f}" '
                       f'fill="{p["canvas"]}" stroke="{c}" '
                       f'stroke-width="2"/>')
        else:
            out.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.1f}" '
                       f'fill="{c}" stroke="{p["ink"]}" '
                       f'stroke-width="0.8"/>')


def bnb_svg(results, j: int, k: int, count: int) -> str:
    """Frame j of a race of Branch-and-Bound searches of one knapsack, k
    evaluations per frame (the summary at frame count): a panel per search
    over the whole width, its tree as far as it has evaluated, its nodes in
    the color of the search (of their worker if it has several), the path
    of the incumbent gold at the end; under the panels the evaluations,
    the nodes pruned and the incumbent of each search, and a bar per search
    of its evaluations (the bars stacked, a scale)."""
    p = colors()
    mode = _MODE["mode"]
    n = len(results)
    trees = [_tree(r.trace) for r in results]
    summary = j >= count
    upto = [len(t.ids) if summary else min(len(t.ids), (j + 1) * k)
            for t in trees]
    W, col = 960, 960 / n
    depth = len(results[0].knapsack)
    dy = min(24.0, 300.0 / max(1, depth))
    hues = pal.side_by_side(n, mode)
    bars = pal.stacked(n, mode)
    many = max(r.trace.workers for r in results) > 1
    wcol = pal.side_by_side(max(r.trace.workers for r in results), mode)
    out = []
    for s, (r, t) in enumerate(zip(results, trees)):
        x0, y0, pw = s * col + 14, 52, col - 28
        _text(out, p, s * col + col / 2, 30, r.name, 18, weight="bold")
        lay = tree_layout(t.ids)
        leaves = max(1, sum(1 for i in lay if 2 * i not in lay
                            and 2 * i + 1 not in lay))
        rad = max(2.0, min(7.0, pw / leaves * 0.38, dy * 0.32))
        shown = list(zip(t.ids[: upto[s]], t.fates[: upto[s]]))
        who = dict(zip(t.ids, t.workers))
        _panel(out, p, lay, shown, x0, y0, pw, dy, rad,
               (lambda i, who=who: wcol[who[i]]) if many
               else (lambda i, h=hues[s]: h),
               _incumbent_path(r.knapsack, r.x) if summary else ())
        y = y0 + depth * dy + 30
        pruned = sum(1 for _, f in shown if f == "pruned")
        best = t.best[upto[s] - 1] if upto[s] else 0
        _text(out, p, s * col + col / 2, y,
              f"evaluated {upto[s]}, pruned {pruned}" +
              (", done" if upto[s] == len(t.ids) else ""), 15)
        _text(out, p, s * col + col / 2, y + 20,
              f"incumbent {best:g}" + (f" of {r.knapsack.optimum()}"
                                       if summary else ""), 14,
              fill=p["muted"])
    y0 = 52 + depth * dy + 76
    top = max(1, max(len(t.ids) for t in trees))
    x1, x2 = 230, 780
    for s in range(n):
        y = y0 + s * 28
        _text(out, p, 24, y + 15, results[s].name, 14, anchor="start")
        wd = (x2 - x1) * upto[s] / top
        out.append(f'<rect x="{x1}" y="{y}" width="{wd:.1f}" height="18" '
                   f'fill="{bars[s]}"/>')
        _text(out, p, x1 + wd + 8, y + 15, str(upto[s]), 14,
              anchor="start")
    yl = y0 + n * 28 + 20
    if many:
        legend = [(f"worker {w}", wcol[w]) for w in range(len(wcol))]
    else:
        legend = [(results[s].name, hues[s]) for s in range(n)]
    legend += [("ring: pruned by its bound", p["muted"]),
               ("cross: infeasible", p["muted"]),
               ("incumbent", p["gold"])]
    yl = _legend(out, p, legend, yl, W)
    opt = results[0].knapsack.optimum()
    line = (f"knapsack of {depth} items, optimum {opt}" if summary
            else f"frame {j} of {count}, {k} evaluations per frame")
    _text(out, p, W - 24, yl + 26, line, 14, p["muted"], anchor="end")
    return svg_page("".join(out), W, yl + 38, W)


def bnb_player(results, frames: int = 60, speed: float = 3.0):
    """The race of the searches, the evaluations spread over the frames,
    and a last frame with the totals [see bnb_svg()]."""
    longest = max(int(r.stats["evaluated"]) for r in results)
    k = max(1, -(-longest // frames))
    count = -(-longest // k)
    return Player(list(range(count + 1)),
                  lambda player, j: bnb_svg(results, j, k, count), speed)


def results_to_json(results) -> str:
    """The results of searches of one knapsack as JSON, to replay them
    where they cannot be run (e.g., the parallel schemes in the
    browser)."""
    kp = results[0].knapsack
    return json.dumps({
        "knapsack": {"profits": kp.profits, "weights": kp.weights,
                     "capacity": kp.capacity, "order": kp.order},
        "results": [{
            "name": r.name, "status": r.status, "value": r.value,
            "bound": r.bound, "x": r.x, "stats": r.stats,
            "workers": r.trace.workers, "dropped": r.trace.dropped,
            "events": {k: v.tolist() for k, v in r.trace.arrays.items()},
        } for r in results],
    })


def results_from_json(text: str) -> list:
    """The results written by :func:`results_to_json`."""
    d = json.loads(text)
    kp = Knapsack(**d["knapsack"])
    types = {"kind": np.uint8, "worker": np.uint32, "other": np.uint32}
    out = []
    for r in d["results"]:
        ev = {k: np.asarray(v, dtype=types.get(
            k, float if k in ("g", "h", "f") else np.uint64))
            for k, v in r["events"].items()}
        out.append(BBResult(r["name"], kp, r["status"], r["value"],
                            r["bound"], r["x"], r["stats"],
                            Trace(ev, r["workers"], r["dropped"])))
    return out


# ---------------------------------------------------------------------------
# the incremental search after the changes of the data


@dataclass
class DayTick:
    """A change of the data and what followed: its description, the ids
    of the leaves of the tree kept before it, the nodes evaluated (and
    their fates) by the incremental search and by the one from scratch,
    their values and the counters of the repair."""

    what: str
    kept: list
    incremental: list
    scratch: list
    values: list
    repair: dict


@dataclass
class KnapsackDay:
    """The changes of a knapsack [see knapsack_day()], with the names of
    the two searches and the first knapsack."""

    knapsack: Knapsack
    names: list
    ticks: list = field(default_factory=list)

    def totals(self) -> list:
        """The evaluations of each search after the first solve."""
        return [sum(len(t.incremental) for t in self.ticks[1:]),
                sum(len(t.scratch) for t in self.ticks[1:])]

    def agree(self) -> bool:
        """True if after every change the two searches found one value."""
        return all(t.values[0] == t.values[1] for t in self.ticks)

    def to_json(self) -> str:
        kp = self.knapsack
        return json.dumps({
            "knapsack": {"profits": kp.profits, "weights": kp.weights,
                         "capacity": kp.capacity, "order": kp.order},
            "names": self.names,
            "ticks": [t.__dict__ for t in self.ticks],
        })

    @classmethod
    def from_json(cls, text: str) -> "KnapsackDay":
        d = json.loads(text)
        day = cls(Knapsack(**d["knapsack"]), d["names"])
        day.ticks = [DayTick(**t) for t in d["ticks"]]
        return day


def _fates(r: BBResult) -> list:
    t = _tree(r.trace)
    return [list(x) for x in zip(t.ids, t.fates)]


def knapsack_day(kp: Knapsack, changes: int = 12, seed: int = 1,
                 scheme: str = "sequential", threads: int = 1) -> KnapsackDay:
    """A first solve, then ``changes`` random changes of the data, half of
    the profit of an item (drawn in the range that keeps the items sorted)
    and half of the capacity (by up to 5 percent, up or down); after each,
    the incremental Branch-and-Bound repairs its tree and the one from
    scratch searches from the root."""
    t = _Day(kp, scheme, threads, seed)
    for _ in range(changes):
        t.change("profit" if t.rnd.random() < 0.5 else "capacity")
    return t.day


class _Day:
    """The incremental search on a knapsack, the search from scratch and
    the day they make: change(kind) changes the data (``profit``, an item
    drawn at random; ``lower`` or ``raise`` the capacity, by up to 5
    percent; ``capacity``, either way) and solves with both."""

    def __init__(self, kp, scheme, threads, seed):
        self.rp = KnapsackReplanner(kp, scheme, threads=threads)
        self.rnd = random.Random(seed)
        first = self.rp.solve()
        self.day = KnapsackDay(kp, [self.rp.name, self.rp._scratch])
        self.day.ticks.append(DayTick("the first search", [], _fates(first),
                                      [], [first.value, first.value], {}))
        self.leaves = first.leaves

    def change(self, kind):
        rp, rnd = self.rp, self.rnd
        if kind == "profit":
            i = rnd.randrange(len(rp.knapsack))
            lo, hi = rp.profit_range(i)
            v = rnd.randint(lo, hi)
            what = (f"the profit of the item {i} goes from "
                    f"{rp.knapsack.profits[i]} to {v}")
            rp.set_profit(i, v)
        else:
            c = rp.knapsack.capacity
            d = rnd.randint(1, max(1, c // 20))
            if kind == "lower" or (kind == "capacity" and rnd.random() < 0.5):
                d = -d
            what = f"the capacity goes from {c} to {c + d}"
            rp.set_capacity(c + d)
        a, b = rp.solve(), rp.scratch()
        self.day.ticks.append(DayTick(what, self.leaves, _fates(a),
                                      _fates(b), [a.value, b.value],
                                      a.repair))
        self.leaves = a.leaves
        return self.day.ticks[-1]


def day_svg(day: KnapsackDay, j: int) -> str:
    """Change j of the day (the summary after the last one): the
    incremental search, the leaves of the tree it kept in the grid color
    and the nodes it evaluated after the change in the primary, beside the
    search from scratch in the complement; the counters of the repair, and
    a bar per search of its evaluations so far."""
    p = colors()
    mode = _MODE["mode"]
    last = len(day.ticks) - 1
    summary = j > last
    t = day.ticks[min(j, last)]
    hues = family_colors(["incremental", "scratch"], mode=mode)
    bars = pal.stacked(2, mode)
    W, col = 960, 480
    depth = len(day.knapsack)
    dy = min(24.0, 300.0 / max(1, depth))
    upto = day.ticks[1: min(j, last) + 1]
    sofar = [sum(len(u.incremental) for u in upto),
             sum(len(u.scratch) for u in upto)]
    out = []
    panels = ((t.incremental, t.kept), (t.scratch, []))
    if j == 0:
        panels = ((t.incremental, []), ([], []))
    for s, (nodes, kept) in enumerate(panels):
        x0, y0, pw = s * col + 14, 52, col - 28
        _text(out, p, s * col + col / 2, 30, day.names[s], 18,
              weight="bold")
        ids = [i for i, _ in nodes] + list(kept)
        lay = tree_layout(ids)
        leaves = max(1, sum(1 for i in lay if 2 * i not in lay
                            and 2 * i + 1 not in lay))
        rad = max(2.0, min(7.0, pw / leaves * 0.38, dy * 0.32))
        if not summary:
            _panel(out, p, lay, [(i, "leaf") for i in kept], x0, y0, pw,
                   dy, rad * 0.8, lambda i: p["ink-t6"], skeleton=True)
            _panel(out, p, lay, [tuple(x) for x in nodes], x0, y0, pw, dy,
                   rad, lambda i, h=hues[s]: h)
        y = y0 + depth * dy + 30
        if summary:
            _text(out, p, s * col + col / 2, y,
                  f"{sofar[s]} evaluations in {last} changes", 15)
        else:
            _text(out, p, s * col + col / 2, y,
                  f"this change: evaluated {len(nodes)}"
                  + (f", value {t.values[s]:g}" if nodes or j else ""), 15)
            _text(out, p, s * col + col / 2, y + 20,
                  f"so far {sofar[s]}", 14, fill=p["muted"])
    y0 = 52 + depth * dy + 76
    top = max(1, max(day.totals()))
    x1, x2 = 260, 780
    for s in range(2):
        y = y0 + s * 28
        _text(out, p, 24, y + 15, day.names[s], 14, anchor="start")
        wd = (x2 - x1) * sofar[s] / top
        out.append(f'<rect x="{x1}" y="{y}" width="{wd:.1f}" height="18" '
                   f'fill="{bars[s]}"/>')
        _text(out, p, x1 + wd + 8, y + 15, str(sofar[s]), 14,
              anchor="start")
    yl = y0 + 2 * 28 + 20
    legend = [("leaf kept from the last search", p["ink-t6"]),
              (f"evaluated by the {day.names[0]}", hues[0]),
              (f"evaluated by the {day.names[1]}", hues[1]),
              ("ring: pruned by its bound", p["muted"])]
    yl = _legend(out, p, legend, yl, W) + 26
    if summary:
        tot = day.totals()
        line = (f"{last} changes: incremental {tot[0]}, from scratch "
                f"{tot[1]} evaluations"
                + (f" ({tot[1] / tot[0]:.1f} times)" if tot[0] else ""))
    elif j == 0:
        line = "the first search, from the root"
    else:
        rp = t.repair
        line = (f"change {j} of {last}: {t.what}; of the "
                f"{rp.get('leaves', 0)} leaves kept, "
                f"{rp.get('seeds', 0)} reopened and "
                f"{rp.get('closed', 0)} still closed"
                + (" (restarted)" if rp.get("restarted") else ""))
    _text(out, p, 24, yl, line, 14, anchor="start")
    return svg_page("".join(out), W, yl + 12, W)


def day_player(day: KnapsackDay, speed: float = 1.0):
    """The day change by change, a frame per change and a last frame with
    the totals [see day_svg()]."""
    return Player(list(range(len(day.ticks) + 1)),
                  lambda player, j: day_svg(day, j), speed)


def knapsack_console(kp: Knapsack, scheme: str = "sequential",
                     threads: int = 1, seed: int = 1):
    """Three buttons that lower the capacity, raise it or change the profit
    of an item; after each change the incremental Branch-and-Bound repairs
    its tree and the one from scratch searches from the root, and the view
    shows what each evaluated for that change [see day_svg()]."""
    import ipywidgets as w

    t = _Day(kp, scheme, threads, seed)
    view = w.HTML(day_svg(t.day, 0))

    def show(kind):
        t.change(kind)
        view.value = day_svg(t.day, len(t.day.ticks) - 1)

    buttons = []
    for label, kind in (("lower the capacity", "lower"),
                        ("raise the capacity", "raise"),
                        ("change a profit", "profit")):
        b = w.Button(description=label, layout=w.Layout(width="auto"))
        b.on_click(lambda _, kind=kind: show(kind))
        buttons.append(b)
    return w.VBox([w.HBox(buttons), view])
