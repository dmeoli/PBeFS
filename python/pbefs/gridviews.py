"""Views of the searches on grid maps, built as those of
:mod:`pbefs.widgets`: SVG frames replayed by a Player.

    grid_race_player    several searches on one grid side by side: the
                        cells expanded shaded by g, the frontier, the path
    owners_svg          the worker that owns each cell, by a distribution
    hda_race_player     HDA* with several distributions side by side, the
                        cells coloured by the worker that expands them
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
        self.n = len(ex)
        self.workers = max(1, t.workers)
        self.by = _Replay(result).count_by if self.workers > 1 else None
        self.gmax = float(result.cost) if result.solved else max(
            1.0, float(self.g.max())
        )

    def at(self, e):
        """The event index of the expansion e (the last one beyond)."""
        return self.ex_events[min(e, self.n - 1)]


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
    """Frame j of a race of searches on one grid, k expansions per frame:
    a panel per search over the whole width, the cells expanded shaded by
    g (a scale of the primary), the frontier in the complement, the cell
    expanded in gold, and once a search has ended its path in gold; under
    the panels, the counters and a bar per search of its expansions so
    far (the bars stacked, a scale)."""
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
    e = j * k
    top = max(r.n for r in reps)
    for c, r in enumerate(reps):
        res, done = r.result, e >= r.n
        x0, y0 = c * col + (col - pw) / 2, 44
        _text(out, p, c * col + col / 2, 30, res.algorithm, 20, weight="bold")
        E = r.at(e)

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
        m = min(e, r.n - 1) + 1
        y = y0 + ph + 26
        line = f"expanded {m}" + (", done" if done else "")
        _text(out, p, c * col + col / 2, y, line)
        _text(
            out, p, c * col + col / 2, y + 22,
            f"path cost {res.cost:.4g}" if done and res.solved
            else f"g {r.g[r.ex_cells[m - 1]]:.4g}",
            fill=p["muted"],
        )
    y0 = 44 + ph + 74
    bars = pal.stacked(len(reps), mode)
    x1, x2 = 150, 760
    for c, r in enumerate(reps):
        y = y0 + c * 30
        m = min(e, r.n - 1) + 1
        _text(out, p, 24, y + 16, r.result.algorithm, 15, anchor="start")
        wd = (x2 - x1) * m / top
        out.append(
            f'<rect x="{x1}" y="{y}" width="{wd:.1f}" height="20" '
            f'fill="{bars[c]}"/>'
        )
        _text(out, p, x1 + wd + 8, y + 16, str(m), 15, anchor="start")
    yl = y0 + len(reps) * 30 + 22
    x = 24
    _text(out, p, x, yl, "g:", 14, p["muted"], anchor="start")
    x += 22
    for c in scale:
        out.append(f'<rect x="{x}" y="{yl - 12}" width="14" height="14" '
                   f'fill="{c}"/>')
        x += 14
    for label, c in (("frontier", frontier), ("expanded now, path",
                                              p["gold"])):
        x += 18
        out.append(f'<rect x="{x}" y="{yl - 12}" width="14" height="14" '
                   f'fill="{c}"/>')
        _text(out, p, x + 20, yl, label, 14, p["muted"], anchor="start")
        x += 26 + 8 * len(label)
    _text(out, p, W - 24, yl, f"frame {j} of {count - 1}, {k} expansions "
          "per frame", 14, p["muted"], anchor="end")
    return svg_page("".join(out), W, yl + 14, W)


def grid_race_player(results, frames=100, speed=8.0):
    """The searches of results, all on the same grid, side by side [see
    grid_race_svg()]; a search must have recorded its generate and expand
    events."""
    reps = [_GridReplay(r) for r in results]
    longest = max(r.n for r in reps)
    k = max(1, -(-longest // frames))
    count = -(-longest // k) + 1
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


def hda_race_svg(reps, j, k, count):
    """Frame j of HDA* with several distributions on one grid: a panel per
    distribution, the cells expanded coloured by the worker that expands
    them, and under the panels the expansions, the share of the nodes sent
    and a bar per distribution split by worker."""
    p = colors()
    grid = reps[0].grid
    W, col = 960, 960 / len(reps)
    size = min((col - 20) / grid.width, 230 / grid.height)
    pw, ph = size * grid.width, size * grid.height
    nw = reps[0].workers
    cs = worker_colors(nw)
    wall, free = p["ink-t2"], p["ink-t8"]
    out = []
    e = j * k
    top = max(r.n for r in reps)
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
        y = y0 + ph + 24
        _text(out, p, c * col + col / 2, y,
              f"expanded {m}" + (", done" if done else ""), 15)
        if done:
            st = res.stats
            lb = max(st["expanded_by"]) / (st["expanded"] / nw)
            _text(out, p, c * col + col / 2, y + 20,
                  f"sent {st['sent'] / max(1, st['generated']):.0%}, "
                  f"balance {lb:.2f}", 14, p["muted"])
    y0 = 40 + ph + 64
    x1, x2 = 120, 760
    for c, r in enumerate(reps):
        y = y0 + c * 28
        m = min(e, r.n - 1) + 1
        _text(out, p, 24, y + 15, r.result.algorithm, 14, anchor="start")
        by, x = r.by[m - 1], x1
        for w in range(nw):
            wd = (x2 - x1) * by[w] / top
            out.append(f'<rect x="{x:.1f}" y="{y}" width="{wd:.1f}" '
                       f'height="19" fill="{cs[w]}"/>')
            x += wd
        _text(out, p, x + 8, y + 15,
              f"{m}  ({' / '.join(str(int(v)) for v in by)})", 14,
              anchor="start")
    yl = y0 + len(reps) * 28 + 22
    x = 24
    _text(out, p, x, yl, "workers:", 14, p["muted"], anchor="start")
    x += 70
    for w, c in enumerate(cs):
        out.append(f'<rect x="{x}" y="{yl - 12}" width="14" height="14" '
                   f'fill="{c}"/>')
        _text(out, p, x + 18, yl, str(w), 13, anchor="start")
        x += 40
    _text(out, p, W - 24, yl, f"frame {j} of {count - 1}, {k} expansions "
          "per frame", 14, p["muted"], anchor="end")
    return svg_page("".join(out), W, yl + 14, W)


def hda_race_player(results, frames=100, speed=8.0):
    """HDA* with the distributions of results, all on the same grid and
    with the same number of workers, side by side [see hda_race_svg()]."""
    reps = [_GridReplay(r) for r in results]
    longest = max(r.n for r in reps)
    k = max(1, -(-longest // frames))
    count = -(-longest // k) + 1
    return Player(list(range(count)),
                  lambda player, j: hda_race_svg(reps, j, k, count), speed)
