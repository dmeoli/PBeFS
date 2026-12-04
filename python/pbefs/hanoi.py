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

A state gives the peg of each disk, 0 the smallest. The disks, stacked, take
a scale of the primary, the largest the darkest; the disk just moved is
gold, cased in the ink. The heuristics, a bar each, are stacked too, and
the distance that remains is the gold mark across them. In the summary and
in the charts the A* searches take the primary and the sorted DDD-A* the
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


def _summary(out, p, s: HanoiStudy, W):
    """The expansions of A* with each heuristic, and the bytes of the
    searches compared, with what the sorted DDD-A* saves."""
    y = 60
    _text(out, p, 24, y, "A*: states expanded with each heuristic", 17,
          weight="bold", anchor="start")
    exp = [int(r.stats["expanded"]) for r in s.by_heuristic]
    bars = pal.stacked(len(exp), _MODE["mode"])
    top = max(exp)
    for k, (n, e) in enumerate(zip(s.names, exp)):
        yy = y + 22 + 30 * k
        _text(out, p, 24, yy + 16, n, 15, anchor="start")
        wd = (W - 400) * e / top
        out.append(f'<rect x="220" y="{yy}" width="{wd:.1f}" height="20" '
                   f'fill="{bars[k]}"/>')
        _text(out, p, 228 + wd, yy + 16, f"{e}", 15, anchor="start")
    y += 22 + 30 * len(exp) + 40
    if s.by_memory:
        _text(out, p, 24, y, f"memory with {s.names[1]}: bytes (and states "
              "expanded)", 17, weight="bold", anchor="start")
        cols = _families([r.algorithm for r in s.by_memory])
        mem = [_bytes(r) for r in s.by_memory]
        top = max(mem)
        for k, r in enumerate(s.by_memory):
            yy = y + 22 + 30 * k
            _text(out, p, 24, yy + 16, r.algorithm, 15, anchor="start")
            wd = (W - 460) * mem[k] / top
            out.append(f'<rect x="250" y="{yy}" width="{wd:.1f}" '
                       f'height="20" fill="{cols[k]}"/>')
            _text(out, p, 258 + wd, yy + 16,
                  f"{_human(mem[k])} ({int(r.stats['expanded'])})", 15,
                  anchor="start")
        y += 22 + 30 * len(mem) + 16
        wide, compact, ddd = mem[0], mem[1], mem[2]
        _text(out, p, 24, y + 10,
              f"the compact layout takes {compact / wide:.0%} of the wide "
              f"one, the sorted DDD-A* (largest g) {ddd / compact:.0%} of "
              "the compact A*,", 15, anchor="start")
        _text(out, p, 24, y + 32,
              "expanding the same layers f below the optimum; with the "
              "least g it expands the whole last layer", 15, anchor="start")
        y += 50
    return y


def hanoi_svg(s: HanoiStudy, j: int) -> str:
    """Move j of the solution (the summary after the last one): the pegs,
    the disk just moved in gold, and, on the right, the heuristics of the
    state against the moves that remain."""
    p, W = colors(), 960
    out = []
    if j > s.moves:
        y = _summary(out, p, s, W)
        _text(out, p, W - 24, y + 14,
              f"{s.hanoi.disks} disks: {s.moves} moves, the least of "
              f"Frame-Stewart ({frame_stewart(s.hanoi.disks)})", 14,
              p["muted"], anchor="end")
        return svg_page("".join(out), W, y + 30, W)
    pegs = s.path[j]
    moving = None
    if j > 0:
        diff = [d for d in range(s.hanoi.disks) if s.path[j - 1][d] != pegs[d]]
        moving = diff[0] if diff else None
    _text(out, p, 24, 34, f"move {j} of {s.moves}", 20, weight="bold",
          anchor="start")
    _pegs(out, p, pegs, s.hanoi.disks, 16, 50, 560, 300, moving)
    x0, x1 = 610, W - 24
    left = s.moves - j
    _text(out, p, x0, 34, "the heuristics of this state", 17,
          weight="bold", anchor="start")
    bars = pal.stacked(len(s.names), _MODE["mode"])
    scale = (x1 - x0 - 120) / max(1, s.moves)
    for k, n in enumerate(s.names):
        y = 70 + 52 * k
        h = s.values[k][j]
        _text(out, p, x0, y + 15, n, 15, anchor="start")
        out.append(f'<rect x="{x0 + 110}" y="{y}" width="{h * scale:.1f}" '
                   f'height="22" fill="{bars[k]}"/>')
        _text(out, p, x0 + 116 + h * scale, y + 16, f"{h:g}", 14,
              anchor="start")
    xm = x0 + 110 + left * scale
    ys, ye = 60, 70 + 52 * len(s.names) - 18
    out.append(f'<line x1="{xm:.1f}" y1="{ys}" x2="{xm:.1f}" y2="{ye}" '
               f'stroke="{p["ink"]}" stroke-width="6"/>')
    out.append(f'<line x1="{xm:.1f}" y1="{ys}" x2="{xm:.1f}" y2="{ye}" '
               f'stroke="{p["gold"]}" stroke-width="3"/>')
    _text(out, p, xm, ye + 18, f"{left} moves left", 13, p["muted"])
    yl = _legend(out, p, [("disks, smallest to largest",
                           pal.stacked(3, _MODE["mode"])[1]),
                          ("the disk just moved, the moves left",
                           p["gold"])], 412, W)
    return svg_page("".join(out), W, yl + 18, W)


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
