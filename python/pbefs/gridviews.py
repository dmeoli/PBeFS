"""Views of the searches on grid maps, built as those of
:mod:`pbefs.widgets`: SVG frames replayed by a Player.

    grid_race_player    several searches on one grid side by side: the
                        cells expanded shaded by g, the frontier, the path
    owners_svg          the worker that owns each cell, by a distribution
    hda_race_player     HDA* with several distributions side by side, the
                        cells coloured by the worker that expands them,
                        the nodes sent between the workers, and a last
                        frame with the expansions, the communication
                        overhead and the load balance of each
    worker_colors       the colors of p workers

The colors follow the rules of :mod:`pbefs.palette`: a scale of the
primary for g, the complement (the ochre) for the frontier, the gold for
the current cell and the path, cased in the ink so that they read on
every cell, side_by_side() for the workers up to 4 and categorical()
beyond.
"""

from __future__ import annotations

from html import escape

import numpy as np

from . import EVENT_KINDS
from . import palette as pal
from .widgets import Player, _MODE, _Replay, colors, svg_page

EXPAND = EVENT_KINDS.index("expand")
GENERATE = EVENT_KINDS.index("generate")
MESSAGE = EVENT_KINDS.index("message")


def worker_colors(p: int) -> list:
    """The colors of p workers: side_by_side() up to 4, categorical()
    beyond, whose smallest distance for color-blind vision
    :func:`pbefs.palette.cvd_distance` gives."""
    mode = _MODE["mode"]
    return pal.side_by_side(p, mode) if p <= 4 else pal.categorical(p, mode)


class _GridReplay:
    """The cells of a search on a grid along its expansions: when each is
    first generated and first expanded (by event index), its g, and the
    worker that expands it."""

    def __init__(self, result):
        g = result.domain
        t = result.trace
        self.result, self.grid = result, g
        n = g.width * g.height
        kind, ids = t["kind"], t["id"].astype(np.int64)
        big = np.iinfo(np.int64).max
        self.gen_at = np.full(n, big, dtype=np.int64)
        self.exp_at = np.full(n, big, dtype=np.int64)
        self.g = np.zeros(n)
        self.owner = np.full(n, -1, dtype=np.int64)
        gen = np.flatnonzero(kind == GENERATE)
        ex = np.flatnonzero(kind == EXPAND)
        # the first event of each cell: reversed, so that the first wins
        self.gen_at[ids[gen][::-1]] = gen[::-1]
        self.exp_at[ids[ex][::-1]] = ex[::-1]
        self.g[ids[ex][::-1]] = t["g"][ex][::-1]
        self.owner[ids[ex][::-1]] = t["worker"][ex][::-1]
        self.ex_events, self.ex_cells = ex, ids[ex]
        self.gen_events = gen
        msg = np.flatnonzero(kind == MESSAGE)
        self.msg_at = msg
        self.msg_src = t["worker"][msg].astype(np.int64)
        self.msg_dst = t["other"][msg].astype(np.int64)
        self.msg_n = t["size"][msg].astype(np.int64)
        self.n = len(ex)
        self.workers = max(1, t.workers)
        self.by = _Replay(result).count_by if self.workers > 1 else None
        self.gmax = float(result.cost) if result.solved else max(
            1.0, float(self.g.max())
        )

    def at(self, e):
        """The event index of the expansion e (the last one beyond)."""
        return self.ex_events[min(e, self.n - 1)]

    def sent(self, E):
        """The nodes sent by each worker to each other one up to the event
        E, as a matrix (rows the senders), and the nodes generated."""
        w = self.workers
        m = np.zeros((w, w), dtype=np.int64)
        k = self.msg_at <= E
        np.add.at(m, (self.msg_src[k], self.msg_dst[k]), self.msg_n[k])
        return m, int(np.count_nonzero(self.gen_events <= E))


def _cells(grid, size, x0, y0, fill_of):
    """The rects of the cells whose fill_of(x, y) is not None."""
    out = []
    for y in range(grid.height):
        for x in range(grid.width):
            c = fill_of(x, y)
            if c:
                out.append(
                    f'<rect x="{x0 + x * size:.1f}" y="{y0 + y * size:.1f}" '
                    f'width="{size:.1f}" height="{size:.1f}" fill="{c}"/>'
                )
    return "".join(out)


def _bar_rows(out, p, names, values, colors_, top, y0, mark=None,
              fmt=str, x1=None, x2=760):
    """A bar per row from y0, the name on the left and the value on the
    right; mark, if given, is a gold tick at that value on every row, and
    the value is written beyond both the bar and the tick; the bars start
    at x1, by default where the longest name ends, and end at x2 for the
    value top. A row whose color is a list is a bar split in parts, its
    value the list of their sizes, written as the sum and the parts."""
    x1 = x1 or max(190, 40 + 8 * max(len(n) for n in names))
    for k, (n, v) in enumerate(zip(names, values)):
        y = y0 + k * 30
        _text(out, p, 24, y + 16, n, 15, anchor="start")
        parts = (list(zip(v, colors_[k])) if isinstance(colors_[k], list)
                 else [(v, colors_[k])])
        x = x1
        for size, color in parts:
            wd = (x2 - x1) * size / top
            out.append(f'<rect x="{x:.1f}" y="{y}" width="{wd:.1f}" '
                       f'height="20" fill="{color}"/>')
            x += wd
        end = x - x1
        if mark is not None:
            xm = x1 + (x2 - x1) * mark / top
            for color, width in ((p["ink"], 6), (p["gold"], 3)):
                out.append(f'<line x1="{xm:.1f}" y1="{y - 3}" x2="{xm:.1f}" '
                           f'y2="{y + 23}" stroke="{color}" '
                           f'stroke-width="{width}"/>')
            end = max(end, xm - x1 + 4)
        label = (fmt(v) if len(parts) == 1 else
                 f"{fmt(sum(v))}  ({' / '.join(fmt(c) for c in v)})")
        _text(out, p, x1 + end + 8, y + 16, label, 15, anchor="start")
    return y0 + len(values) * 30


def _legend(out, p, entries, y, width, x0=24):
    """Draws the legend entries (label, color) from x0 at the baseline y,
    going to a new row where the next one would pass width, and returns
    the baseline of the last row."""
    x = x0
    for label, color in entries:
        if x > x0 and x + 34 + 7 * len(label) > width:
            x, y = x0, y + 22
        out.append(f'<rect x="{x}" y="{y - 12}" width="14" height="14" '
                   f'fill="{color}"/>')
        _text(out, p, x + 20, y, label, 13, p["muted"], anchor="start")
        x += 34 + 7 * len(label)
    return y


def _footer(out, p, legend, y, W, info=(), line=""):
    """The rows under the bars, the same in every view: the legend from the
    baseline y, the lines of info on the left, and the step line on the
    right of the last row; returns the height of the frame. A player keeps
    the same legend and as many lines of info in all its frames, the
    summary too, so that its frames have the same height."""
    y = _legend(out, p, legend, y, W) + 30
    for s in info:
        _text(out, p, 24, y, s, 14, anchor="start")
        y += 22
    _text(out, p, W - 24, y, line, 14, p["muted"], anchor="end")
    return y + 14


def _path(grid, path, size, x0, y0, color, width=3):
    """The path as a line of the color over a casing of the ink, so that
    it reads on every cell."""
    pts = " ".join(
        f"{x0 + (x + 0.5) * size:.1f},{y0 + (y + 0.5) * size:.1f}"
        for x, y in path
    )
    case = width + 2 * max(1.0, 0.3 * width)
    line = (
        f'<polyline points="{pts}" fill="none" stroke="{{}}" '
        f'stroke-width="{{:.1f}}" stroke-linejoin="round" '
        f'stroke-linecap="round"/>'
    )
    return line.format(colors()["ink"], case) + line.format(color, width)


def _ends(grid, size, x0, y0, p):
    out = []
    for (x, y), label in ((grid.start, "S"), (grid.goal, "G")):
        cx, cy = x0 + (x + 0.5) * size, y0 + (y + 0.5) * size
        out.append(
            f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{size * 0.7:.1f}" '
            f'fill="{p["ink"]}"/><text x="{cx:.1f}" y="{cy + 4:.1f}" '
            f'font-size="{max(9, size):.0f}" text-anchor="middle" '
            f'fill="{p["canvas"]}">{label}</text>'
        )
    return "".join(out)


def _text(out, p, x, y, s, size=16, fill=None, weight="normal",
          anchor="middle"):
    out.append(
        f'<text x="{x:.0f}" y="{y:.0f}" font-size="{size}" '
        f'font-weight="{weight}" text-anchor="{anchor}" '
        f'fill="{fill or p["ink"]}">{escape(s)}</text>'
    )


def grid_race_svg(reps, j, k, count):
    """Frame j of a race of searches on one grid, k expansions per frame
    (the summary on the last frame, j = count - 1): a panel per search
    over the whole width, the cells expanded shaded by g (a scale of the
    primary), the frontier in the complement, the cell expanded in gold,
    and once a search has ended its path in gold; under the panels, the
    counters and a bar per search of its expansions so far (the bars
    stacked, a scale)."""
    p = colors()
    mode = _MODE["mode"]
    grid = reps[0].grid
    W, col = 960, 960 / len(reps)
    size = min((col - 24) / grid.width, 300 / grid.height)
    pw, ph = size * grid.width, size * grid.height
    scale = pal.sequential(8, mode)[2:]
    frontier = pal.rgb2hex(
        pal.mix(pal.hex2rgb(p["ochre"]), pal.pct(2), pal.hex2rgb(p["canvas"]))
    )
    wall, free = p["ink-t2"], p["ink-t8"]
    out = []
    summary = j >= count - 1
    e = j * k
    top = max(r.n for r in reps)
    for c, r in enumerate(reps):
        res = r.result
        done = summary or e >= r.n
        x0, y0 = c * col + (col - pw) / 2, 44
        _text(out, p, c * col + col / 2, 30, res.algorithm, 20, weight="bold")
        E = r.at(r.n - 1 if summary else e)

        def fill(x, y, r=r, E=E):
            if grid.blocked(x, y):
                return wall
            i = y * grid.width + x
            if r.exp_at[i] <= E:
                lv = min(1.0, r.g[i] / r.gmax)
                return scale[min(len(scale) - 1, int(lv * len(scale)))]
            if r.gen_at[i] <= E:
                return frontier
            return free

        out.append(_cells(grid, size, x0, y0, fill))
        if done and res.solved:
            out.append(_path(grid, res.path, size, x0, y0, p["gold"],
                             max(2, size * 0.45)))
        else:
            x, y = grid.decode(r.ex_cells[min(e, r.n - 1)])
            out.append(
                f'<rect x="{x0 + x * size:.1f}" y="{y0 + y * size:.1f}" '
                f'width="{size:.1f}" height="{size:.1f}" '
                f'fill="{p["gold"]}" stroke="{p["ink"]}" '
                f'stroke-width="{max(1.0, size / 6):.1f}"/>'
            )
        out.append(_ends(grid, size, x0, y0, p))
        m = r.n if summary else min(e, r.n - 1) + 1
        y = y0 + ph + 26
        cost = (f"path cost {res.cost:.4g}" if res.solved
                else "no path")
        if summary:
            line = f"{r.n} expansions"
        else:
            line = f"expanded {m}" + (", done" if done else "")
        _text(out, p, c * col + col / 2, y, line)
        _text(out, p, c * col + col / 2, y + 22,
              cost if done else f"g {r.g[r.ex_cells[m - 1]]:.4g}",
              fill=p["muted"])
    y0 = 44 + ph + 74
    counts = [r.n if summary else min(e, r.n - 1) + 1 for r in reps]
    y = _bar_rows(out, p, [r.result.algorithm for r in reps], counts,
                  pal.stacked(len(reps), mode), top, y0, x1=150)
    legend = [("expanded, near the start", scale[0]),
              ("expanded, far from it", scale[-1]),
              ("generated, not yet expanded", frontier),
              ("expanded now, then the path", p["gold"])]
    if summary:
        line = "summary: " + ", ".join(
            f"{r.result.algorithm} {r.n}" for r in reps) + " expansions"
    else:
        line = f"frame {j} of {count - 2}, {k} expansions per frame"
    h = _footer(out, p, legend, y + 22, W, line=line)
    return svg_page("".join(out), W, h, W)


def grid_race_player(results, frames=100, speed=8.0):
    """The searches of results, all on the same grid, side by side, and a
    last frame with the summary [see grid_race_svg()]; a search must have
    recorded its generate and expand events."""
    reps = [_GridReplay(r) for r in results]
    longest = max(r.n for r in reps)
    k = max(1, -(-longest // frames))
    count = -(-longest // k) + 2
    return Player(list(range(count)),
                  lambda player, j: grid_race_svg(reps, j, k, count), speed)


def owners_svg(grid, panels, width=960):
    """The owner of each cell of the grid for each (title, owners, p) of
    panels, side by side, with the legend of the workers."""
    p = colors()
    col = width / len(panels)
    size = min((col - 20) / grid.width, 240 / grid.height)
    out = []
    for c, (title, own, n) in enumerate(panels):
        cs = worker_colors(n)
        x0 = c * col + (col - size * grid.width) / 2
        _text(out, p, c * col + col / 2, 24, title, 17, weight="bold")

        def fill(x, y, own=own, cs=cs):
            o = own[y][x]
            return p["ink-t2"] if o < 0 else cs[o]

        out.append(_cells(grid, size, x0, 36, fill))
    y = 36 + size * grid.height + 26
    n = panels[0][2]
    x = 24
    _text(out, p, x, y, "workers:", 14, p["muted"], anchor="start")
    x += 70
    for w, c in enumerate(worker_colors(n)):
        out.append(f'<rect x="{x}" y="{y - 12}" width="14" height="14" '
                   f'fill="{c}"/>')
        _text(out, p, x + 18, y, str(w), 13, anchor="start")
        x += 40
    return svg_page("".join(out), width, y + 12, width)


def _messages(out, p, m, top, cs, cx, cy, r):
    """The workers on a ring of radius r around (cx, cy), in their colors,
    and the nodes sent from each to each other one as a line in the color
    of the sender, as wide as its share of top, drawn beside the line of
    the opposite direction."""
    w = len(cs)
    at = [(cx + r * np.sin(2 * np.pi * i / w),
           cy - r * np.cos(2 * np.pi * i / w)) for i in range(w)]
    for i in range(w):
        for j in range(w):
            if i == j or m[i, j] == 0:
                continue
            (x1, y1), (x2, y2) = at[i], at[j]
            dx, dy = x2 - x1, y2 - y1
            n = max(1e-9, float(np.hypot(dx, dy)))
            ox, oy = -dy / n * 2.5, dx / n * 2.5  # the side of i to j
            out.append(
                f'<line x1="{x1 + ox:.1f}" y1="{y1 + oy:.1f}" '
                f'x2="{x2 + ox:.1f}" y2="{y2 + oy:.1f}" stroke="{cs[i]}" '
                f'stroke-width="{0.6 + 6 * m[i, j] / top:.2f}" '
                f'stroke-linecap="round"/>')
    for i, (x, y) in enumerate(at):
        out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="7" fill="{cs[i]}" '
                   f'stroke="{p["ink"]}" stroke-width="1"/>')


def hda_race_svg(reps, j, k, count):
    """Frame j of HDA* with several distributions on one grid: a panel per
    distribution, the cells expanded coloured by the worker that expands
    them, under each panel the nodes sent so far between the workers
    (those of the worker i to the worker j drawn from i in its color, as
    wide as their number) and their share of the nodes generated, and a
    bar per distribution split by worker; the last frame (j = count - 1)
    gives instead, for each distribution, the expansions, the
    communication overhead CO (the nodes sent over those generated) and
    the load balance LB (the largest expansions of a worker over their
    mean), which a distribution trades against each other."""
    p = colors()
    grid = reps[0].grid
    n = len(reps)
    W, col = 960, 960 / n
    size = min((col - 20) / grid.width, 230 / grid.height)
    pw, ph = size * grid.width, size * grid.height
    nw = reps[0].workers
    cs = worker_colors(nw)
    wall, free = p["ink-t2"], p["ink-t8"]
    out = []
    summary = j == count - 1
    e = (count - 2) * k if summary else j * k
    top = max(r.n for r in reps)
    ring = min(34.0, col / 2 - 24)
    flows = [r.sent(r.at(r.n - 1))[0] for r in reps]
    peak = max(1, max(int(f.max()) for f in flows))
    for c, r in enumerate(reps):
        res, done = r.result, e >= r.n
        x0, y0 = c * col + (col - pw) / 2, 40
        _text(out, p, c * col + col / 2, 26, res.algorithm, 18, weight="bold")
        E = r.at(e)

        def fill(x, y, r=r, E=E):
            if grid.blocked(x, y):
                return wall
            i = y * grid.width + x
            if r.exp_at[i] <= E:
                return cs[r.owner[i]]
            return free

        out.append(_cells(grid, size, x0, y0, fill))
        if done and res.solved:
            out.append(_path(grid, res.path, size, x0, y0, p["gold"],
                             max(2, size * 0.45)))
        out.append(_ends(grid, size, x0, y0, p))
        m = min(e, r.n - 1) + 1
        y = y0 + ph + 22
        _text(out, p, c * col + col / 2, y,
              f"expanded {m}" + (", done" if done else ""), 15)
        sent, gen = r.sent(E)
        _text(out, p, c * col + col / 2, y + 19,
              f"sent {int(sent.sum())} of {gen} generated", 13, p["muted"])
        _messages(out, p, sent, peak, cs, c * col + col / 2,
                  y + 38 + ring, ring)
    y0 = 40 + ph + 22 + 38 + 2 * ring + 26
    names = [r.result.algorithm for r in reps]
    if summary:
        _text(out, p, 24, y0 + 4, "nodes sent over those generated (the "
              "bar), load of the busiest worker over the mean, and "
              "expansions", 14, p["muted"], anchor="start")
        st = [r.result.stats for r in reps]
        y = _bar_rows(out, p, names, [s["co"] for s in st],
                      pal.stacked(n, _MODE["mode"]), 1, y0 + 16, x1=120,
                      fmt=lambda v: "")
        for c, s in enumerate(st):
            x = 120 + (760 - 120) * s["co"]
            _text(out, p, x + 8, y0 + 16 + c * 30 + 16,
                  f"{s['co']:.0%} sent, load {s['lb']:.2f}, "
                  f"{s['expanded']} expansions", 15, anchor="start")
    else:
        _text(out, p, 24, y0 + 4, "nodes expanded so far, by worker", 14,
              p["muted"], anchor="start")
        y = _bar_rows(out, p, names,
                      [[int(v) for v in r.by[min(e, r.n - 1)]] for r in reps],
                      [list(cs)] * n, top, y0 + 16, x1=120)
    legend = [(f"worker {w}", c) for w, c in enumerate(cs)]
    legend += [("path", p["gold"])]
    info = ["under a panel, a line from a worker in its color: the nodes "
            "it sent to the other one, as wide as their number"]
    line = (f"summary, {nw} workers" if summary else
            f"frame {j} of {count - 2}, {k} expansions per frame")
    h = _footer(out, p, legend, y + 22, W, info, line)
    return svg_page("".join(out), W, h, W)


def hda_race_player(results, frames=100, speed=8.0):
    """HDA* with the distributions of results, all on the same grid and
    with the same number of workers, side by side, and a last frame with
    the summary [see hda_race_svg()]; the results must hold the events
    expand, generate and message."""
    reps = [_GridReplay(r) for r in results]
    longest = max(r.n for r in reps)
    k = max(1, -(-longest // frames))
    count = -(-longest // k) + 2
    return Player(list(range(count)),
                  lambda player, j: hda_race_svg(reps, j, k, count), speed)
