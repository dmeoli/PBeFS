"""The Towers of Hanoi with four pegs, drawn: the disks moving along an
optimal solution, the heuristics of the pattern databases against the
distance that remains, and what the searches of PBeFS spend on them, the
expansions of A* with each heuristic and the bytes of A* with the wide and
the compact layout and of the sorted DDD-A*.

    HanoiStudy      a puzzle, an optimal solution and the results of the
                    searches on it
    hanoi_study     runs them
    hanoi_svg       frame j of the solution, the last one the summary
    hanoi_player    the solution replayed move by move
    layers_chart    the expansions of each layer f, by A* and by the sorted
                    DDD-A* (largest and least g)
    memory_chart    the bytes of each search, with its expansions

A state gives the peg of each disk, 0 the smallest. A frame has a panel per
heuristic, as the views of the other games; the disks, stacked, take a
scale of the primary, the largest the darkest, and the disk just moved is
gold, cased in the ink. The bars of the heuristics are stacked too, and
the moves that remain are a gold tick on each. In the summary and in the
charts the A* searches take the primary and the sorted DDD-A* the
complement, their variants the tints [see :mod:`pbefs.palette`].
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np

from . import Hanoi, astar, frame_stewart, sorted_ddd
from . import palette as pal
from .gridviews import _legend, _text
from .widgets import Player, _MODE, colors, family_colors, svg_page

@dataclass
class HanoiStudy:
    """An instance of the Towers of Hanoi, the states of an optimal solution
    (from A* with the first heuristic), the value of each heuristic on
    them, the A* with each heuristic (``by_heuristic``) and the searches
    whose memory is compared (``by_memory``: A* with the wide and the
    compact layout, the sorted DDD-A* with the largest and the least g)."""

    hanoi: Hanoi
    path: list
    names: list
    values: list
    by_heuristic: list = field(default_factory=list)
    by_memory: list = field(default_factory=list)

    @property
    def moves(self) -> int:
        return len(self.path) - 1


def hanoi_study(disks: int = 8, heuristics=([(4, 4)], [(4, 4), (2, 6)]),
                memory: bool = True) -> HanoiStudy:
    """A* on the Towers of Hanoi of the disks, from the peg 0 to the peg 3,
    blind and with each heuristic (a list of partitions, see
    :class:`pbefs.Hanoi`), and, if ``memory``, A* with the wide layout and
    the sorted DDD-A* both ways with the first heuristic."""
    base = Hanoi(disks, heuristic=heuristics[0])
    blind = base.with_heuristic(())
    runs = [astar(blind, events=["expand"])]
    runs += [astar(base.with_heuristic(h), events=["expand"])
             for h in heuristics]
    path = list(runs[1].path)
    names = ["blind"] + [base.with_heuristic(h).heuristic_name
                         for h in heuristics]
    values = [[0] * len(path)] + [base.with_heuristic(h).heuristics(path)
                                  for h in heuristics]
    for r, n in zip(runs, names):
        r.algorithm = f"A*, {n}"
    mem = []
    if memory:
        mem = [astar(base, layout="wide", events=["expand"]),
               replace(runs[1], algorithm="A*, compact"),
               sorted_ddd(base), sorted_ddd(base, dive=False)]
        mem[0].algorithm = "A*, wide"
        mem[2].algorithm = "sorted DDD-A*, largest g"
        mem[3].algorithm = "sorted DDD-A*, least g"
    study = HanoiStudy(base, path, names, values, runs, mem)
    return study


def _bytes(r) -> int:
    """The bytes of a search: those of the nodes and of CLOSED for A*, the
    largest of OPEN, CLOSED and the bucket for the sorted DDD-A*."""
    return int(r.report["peak_bytes"]) if r.report else int(r.stats["bytes"])


def _human(b: float) -> str:
    for unit in ("B", "KB", "MB", "GB"):
        if b < 1024 or unit == "GB":
            return f"{b:.0f} {unit}" if unit == "B" else f"{b:.1f} {unit}"
        b /= 1024


def _families(names) -> list:
    return family_colors(["ddd" if n.startswith("sorted") else "astar"
                          for n in names], ("astar", "ddd"), _MODE["mode"])


def _pegs(out, p, pegs, disks, x0, y0, w, h, moving=None):
    """The four pegs of width w and height h from (x0, y0), the disks on
    them, moving the disk just moved."""
    scale = pal.stacked(disks, _MODE["mode"])[::-1]   # the largest darkest
    pw, base = w / 4, y0 + h
    dh = min(18.0, (h - 30) / disks)
    out.append(f'<rect x="{x0 + 8}" y="{base}" width="{w - 16}" height="6" '
               f'fill="{p["muted"]}"/>')
    for q in range(4):
        cx = x0 + pw * (q + 0.5)
        out.append(f'<rect x="{cx - 3:.1f}" y="{y0 + 10}" width="6" '
                   f'height="{h - 10}" fill="{p["muted"]}"/>')
        on = sorted((d for d in range(disks) if pegs[d] == q), reverse=True)
        for level, d in enumerate(on):
            dw = 24 + (pw - 34) * (d + 1) / disks
            y = base - (level + 1) * dh
            fill = p["gold"] if d == moving else scale[d]
            stroke = (f' stroke="{p["ink"]}" stroke-width="2.5"'
                      if d == moving else "")
            out.append(f'<rect x="{cx - dw / 2:.1f}" y="{y + 1:.1f}" '
                       f'width="{dw:.1f}" height="{dh - 2:.1f}" rx="4" '
                       f'fill="{fill}"{stroke}/>')
        _text(out, p, cx, base + 26, f"peg {q}", 13, p["muted"])


def _bar_rows(out, p, names, values, colors_, top, y0, mark=None,
              fmt=str, x1=None):
    """A bar per row from y0, the name on the left and the value on the
    right; mark, if given, is a gold tick at that value on every row, and
    the value is written beyond both the bar and the tick; the bars start
    at x1, by default where the longest name ends."""
    x1, x2 = x1 or max(190, 40 + 8 * max(len(n) for n in names)), 760
    for k, (n, v) in enumerate(zip(names, values)):
        y = y0 + k * 30
        _text(out, p, 24, y + 16, n, 15, anchor="start")
        wd = (x2 - x1) * v / top
        out.append(f'<rect x="{x1}" y="{y}" width="{wd:.1f}" height="20" '
                   f'fill="{colors_[k]}"/>')
        end = wd
        if mark is not None:
            xm = x1 + (x2 - x1) * mark / top
            for color, width in ((p["ink"], 6), (p["gold"], 3)):
                out.append(f'<line x1="{xm:.1f}" y1="{y - 3}" x2="{xm:.1f}" '
                           f'y2="{y + 23}" stroke="{color}" '
                           f'stroke-width="{width}"/>')
            end = max(wd, xm - x1 + 4)
        _text(out, p, x1 + end + 8, y + 16, fmt(v), 15, anchor="start")
    return y0 + len(values) * 30


def hanoi_svg(s: HanoiStudy, j: int) -> str:
    """Move j of the solution (the summary after the last one): a panel per
    heuristic over the whole width, the pegs with the disk just moved in
    gold; under the panels the heuristic of the state and the expansions
    of A* with it, and a bar per heuristic of its value on the state
    (stacked, a scale) against the moves that remain (the gold tick); the
    summary gives the expansions of A* with each heuristic and the memory
    of the searches."""
    p, mode = colors(), _MODE["mode"]
    n, W = len(s.names), 960
    col = W / n
    summary = j > s.moves
    jj = min(j, s.moves)
    pegs = s.path[jj]
    moving = None
    if 0 < j <= s.moves:
        moving = next(d for d in range(s.hanoi.disks)
                      if s.path[j - 1][d] != pegs[d])
    exp = [int(r.stats["expanded"]) for r in s.by_heuristic]
    left = s.moves - jj
    out = []
    pw, ph, y0 = col - 24, 190, 44
    for k in range(n):
        x0 = k * col + 12
        _text(out, p, k * col + col / 2, 30, f"A*, {s.names[k]}", 20,
              weight="bold")
        _pegs(out, p, pegs, s.hanoi.disks, x0, y0, pw, ph, moving)
        y = y0 + ph + 60
        h = s.values[k][jj]
        if summary:
            _text(out, p, k * col + col / 2, y,
                  f"{exp[k]} expansions, {s.moves} moves")
            _text(out, p, k * col + col / 2, y + 22,
                  f"h of the start {s.values[k][0]:g} of {s.moves}",
                  fill=p["muted"])
        else:
            _text(out, p, k * col + col / 2, y,
                  f"this move: h = {h:g}, {left} moves left")
            _text(out, p, k * col + col / 2, y + 22,
                  f"A* expands {exp[k]} states with it", fill=p["muted"])
    y = y0 + ph + 60 + 48
    bars = pal.stacked(n, mode)
    legend = [("disks, the largest the darkest", pal.stacked(3, mode)[1])]
    if summary:
        heur = [f"A*, {m}" for m in s.names]
        names = [r.algorithm for r in s.by_memory]
        x1 = max(190, 40 + 8 * max(len(m) for m in heur + names))
        y = _bar_rows(out, p, heur, exp, bars, max(exp), y, x1=x1)
        if s.by_memory:
            mem = [_bytes(r) for r in s.by_memory]
            y = _bar_rows(out, p, names, mem, _families(names), max(mem),
                          y + 16, fmt=_human, x1=x1)
            legend += [("A*", _families(["A*"])[0]),
                       ("sorted DDD-A*", _families(["sorted"])[0])]
    else:
        y = _bar_rows(out, p, [f"h, {m}" for m in s.names],
                      [s.values[k][jj] for k in range(n)], bars,
                      max(1, s.moves), y, mark=left, fmt=lambda v: f"{v:g}")
        legend += [("the disk just moved, the moves left", p["gold"])]
    yl = _legend(out, p, legend, y + 22, W) + 30
    if summary:
        if s.by_memory:
            mem = [_bytes(r) for r in s.by_memory]
            for line in (
                    f"the compact layout takes {mem[1] / mem[0]:.0%} of the "
                    f"bytes of the wide one, the sorted DDD-A* with the "
                    f"largest g {mem[2] / mem[1]:.0%} of the compact A*,",
                    "expanding the same layers f below the optimum; with "
                    "the least g it expands the whole last layer"):
                _text(out, p, 24, yl, line, 14, anchor="start")
                yl += 22
        line = (f"{s.hanoi.disks} disks: {s.moves} moves, the least of "
                f"Frame-Stewart ({frame_stewart(s.hanoi.disks)})")
    else:
        if moving is None:
            line = f"the start: {s.hanoi.disks} disks on the peg 0"
        else:
            line = (f"move {j} of {s.moves}: the disk {moving + 1} from the "
                    f"peg {s.path[j - 1][moving]} to the peg "
                    f"{pegs[moving]}")
    _text(out, p, W - 24, yl, line, 14, p["muted"], anchor="end")
    return svg_page("".join(out), W, yl + 14, W)


def hanoi_player(s: HanoiStudy, speed: float = 1.5):
    """The solution move by move, and a last frame with the expansions and
    the memory of the searches [see hanoi_svg()]."""
    return Player(list(range(s.moves + 2)),
                  lambda player, j: hanoi_svg(s, j), speed)


def _layers_astar(r) -> dict:
    f = r.trace.of("expand")["f"]
    vals, counts = np.unique(f.astype(int), return_counts=True)
    return dict(zip(vals.tolist(), counts.tolist()))


def layers_chart(s: HanoiStudy, ax=None):
    """The states expanded in each layer f by A* and by the sorted DDD-A*,
    which are the same below the optimum (the theorem of chapter 4 of the
    manual): the sorted DDD-A* with the least g expands the whole last
    layer, with the largest g it dives to the goal as A* does."""
    import matplotlib.pyplot as plt

    if ax is None:
        ax = plt.subplots(figsize=(7, 3.2))[1]
    runs = [s.by_memory[1], s.by_memory[2], s.by_memory[3]]
    cols = _families([r.algorithm for r in runs])
    a = _layers_astar(runs[0])
    xs = sorted(a)
    ax.plot(xs, [a[x] for x in xs], "o-", color=cols[0], label="A*")
    for r, c, m in ((runs[1], cols[1], "s--"), (runs[2], cols[2], "^:")):
        lay = r.report["layers"]
        xs = [f for f, e in enumerate(lay) if e]
        ax.plot(xs, [lay[f] for f in xs], m, color=c, label=r.algorithm)
    ax.set_xlabel("layer f = g + h")
    ax.set_ylabel("states expanded")
    ax.set_yscale("log")
    ax.legend(frameon=False)
    return ax


def memory_chart(s: HanoiStudy, ax=None):
    """The bytes of each search of ``by_memory``, with its expansions."""
    import matplotlib.pyplot as plt

    if ax is None:
        ax = plt.subplots(figsize=(7, 2.6))[1]
    names = [r.algorithm for r in s.by_memory]
    mem = [_bytes(r) / 2 ** 20 for r in s.by_memory]
    ax.barh(range(len(mem)), mem, color=_families(names))
    for k, r in enumerate(s.by_memory):
        ax.text(mem[k], k, f"  {mem[k]:.2f} MB ({int(r.stats['expanded'])})",
                va="center")
    ax.set_yticks(range(len(mem)), names)
    ax.invert_yaxis()
    ax.set_xlabel("MB")
    ax.set_xlim(0, max(mem) * 1.45)
    return ax
