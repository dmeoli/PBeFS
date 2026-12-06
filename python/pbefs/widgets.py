"""Views of the searches of PBeFS for the notebooks, built on ipywidgets.

The boards are SVG inside ipywidgets.HTML and the animations are timed by
ipywidgets.Play in the browser, so that they run in Jupyter, JupyterLab,
Colab and JupyterLite alike. A Player replays a list of frames computed
beforehand from the traces of the searches, which run in the C++ of PBeFS.

    Player          Play, Step, Reset, a slider and the speed, over frames
    path_player     the solution path of a search, the tiles sliding
    race_player     the expansions of several searches side by side, a
                    frame per k expansions, the workers of HDA* coloured
    depth_chart     the nodes expanded per depth (g), per search
    growth_chart    the size of OPEN and of CLOSED along the expansions

The colors are those of :mod:`pbefs.palette`.
"""

from __future__ import annotations

import itertools
from html import escape

import numpy as np

from . import EVENT_KINDS, INCREMENTAL
from . import palette as pal

_ids = itertools.count()
_MODE = {"mode": "light"}

EXPAND = EVENT_KINDS.index("expand")
PUSH = EVENT_KINDS.index("push")
POP = EVENT_KINDS.index("pop")
THRESHOLD = EVENT_KINDS.index("threshold")


def set_mode(mode: str = "light") -> None:
    """The palette of the views, light or dark."""
    _MODE["mode"] = mode


def colors() -> dict:
    return pal.palette(mode=_MODE["mode"])


def series_colors(names) -> dict:
    """A color per search, for searches whose marks sit side by side
    (bars at one abscissa, lines): the primary and its complement in turn
    [see palette.side_by_side()]."""
    return dict(zip(names, pal.side_by_side(len(names), _MODE["mode"])))


def family_colors(families, order=(), mode: str | None = None) -> list:
    """A color per search, for searches side by side that belong to
    families (e.g., the incremental ones and A* from scratch): the
    families take the primary and its complement, those of ``order`` first
    and the others in the order of their first appearance, and the
    searches of a family the hue of the family, the later ones in its
    tints, so that the contrast that matters is the one between families
    [see palette.side_by_side()]."""
    p = pal.palette(mode=mode or _MODE["mode"])
    canvas = pal.hex2rgb(p["canvas"])
    hues = (pal.hex2rgb(p["primary"]), pal.hex2rgb(p["ochre"]))
    order, seen, out = list(order), {}, []
    for f in families:
        if f not in order:
            order.append(f)
        k = order.index(f)
        c = hues[k % 2]
        if k >= 2:
            c = pal.mix(c, pal.pct(k // 2), canvas)
        step = seen.get(f, 0)
        seen[f] = step + 1
        out.append(pal.rgb2hex(pal.mix(c, pal.pct(step), canvas)
                               if step else c))
    return out


def incremental_colors(names, mode: str | None = None) -> list:
    """The colors of incremental searches side by side with A* from
    scratch, given their names: the incremental ones the primary and its
    tints, A* from scratch the complement [see family_colors()]."""
    return family_colors(["scratch" if n == INCREMENTAL["astar"]
                          else "incremental" for n in names],
                         ("incremental", "scratch"), mode)


def svg_page(body: str, width: float, height: float, max_width: float) -> str:
    p = colors()
    return (
        f'<svg viewBox="0 0 {width} {height}" style="width:100%;max-width:{max_width}px;'
        f'height:auto;font-family:sans-serif" xmlns="http://www.w3.org/2000/svg">'
        f'<rect width="{width}" height="{height}" fill="{p["canvas"]}"/>{body}</svg>'
    )


# ______________________________________________________________________________
# Player


class Player:
    """Replays a list of frames with Play/Pause, Step, Reset, a slider over the
    frames and the speed; render(player, i) returns the HTML of frame i
    (player.shown is the frame on show before it, or None)."""

    def __new__(cls, frames, render, speed=2.0):
        import ipywidgets as w

        last = max(len(frames) - 1, 0)
        box = w.VBox()
        timer = w.Play(
            min=0,
            max=last,
            interval=int(1000 / speed),
            show_repeat=False,
            layout=w.Layout(display="none"),
        )
        slider = w.IntSlider(
            min=0,
            max=last,
            description="Step",
            continuous_update=True,
            layout=w.Layout(width="360px"),
        )
        w.jslink((timer, "value"), (slider, "value"))
        play = w.ToggleButton(
            description="Play", icon="play", layout=w.Layout(width="90px")
        )
        w.jslink((play, "value"), (timer, "playing"))
        step = w.Button(
            description="Step",
            icon="step-forward",
            layout=w.Layout(width="90px"),
        )
        reset = w.Button(
            description="Reset", icon="undo", layout=w.Layout(width="90px")
        )
        rate = w.FloatSlider(
            value=speed,
            min=0.5,
            max=20,
            step=0.5,
            description="Steps/s",
            readout_format=".1f",
            layout=w.Layout(width="280px"),
        )
        view = w.HTML()
        box.frames, box.render, box.shown = frames, render, None
        box.slider, box.play_button, box.step_button = slider, play, step
        box.reset_button, box.speed, box.view, box.timer = (
            reset,
            rate,
            view,
            timer,
        )

        def show(i):
            view.value = render(box, i)
            box.shown = i
            if i == last:
                play.value = False

        def on_play(change):
            play.description = "Pause" if change["new"] else "Play"
            play.icon = "pause" if change["new"] else "play"
            if change["new"] and slider.value == slider.max:
                slider.value = 0

        def on_step(_):
            play.value = False
            if slider.value < slider.max:
                slider.value += 1

        def on_reset(_):
            play.value = False
            slider.value = 0

        slider.observe(lambda c: show(c["new"]), "value")
        play.observe(on_play, "value")
        step.on_click(on_step)
        reset.on_click(on_reset)
        rate.observe(
            lambda c: setattr(timer, "interval", int(1000 / c["new"])), "value"
        )
        controls = w.HBox(
            [play, step, reset, slider, rate, timer],
            layout=w.Layout(flex_flow="row wrap"),
        )
        box.children = [controls, view]
        box.add_class("pbefs-player")
        box.show = show
        show(0)
        return box


# ______________________________________________________________________________
# boards


def board_svg(
    tiles,
    side=3,
    previous=None,
    *,
    cell=56,
    outline=None,
    goal=None,
    heat=True,
    duration=0.3,
    label=None,
) -> str:
    """A sliding-tile board, the blank 0. With heat, each tile is filled by
    a tint of the primary after its Manhattan distance from its goal cell
    (the farther, the deeper); outline is the color of a frame around the
    board (the worker of HDA*, or the gold of the current node). If the
    previous board differs by one move, the moved tile slides."""
    p = colors()
    gap = 4
    w = side * cell + gap
    top = 18 if label else 0
    scale = [
        p["primary-t6"],
        p["primary-t4"],
        p["primary-t3"],
        p["primary-t2"],
        p["primary-t1"],
        p["primary"],
    ]
    key = f"pbefs-slide-{next(_ids)}"
    moved, style = None, ""
    if previous is not None and tuple(previous) != tuple(tiles):
        blank, old = list(tiles).index(0), list(previous).index(0)
        moved = old
        dx, dy = (
            (blank % side - old % side) * cell,
            (blank // side - old // side) * cell,
        )
        style = (
            f"<style>@keyframes {key} {{ from {{ transform: translate({dx}px,{dy}px); }} "
            f"to {{ transform: translate(0,0); }} }} .{key} {{ animation: {key} "
            f"{duration}s ease-in-out; }}</style>"
        )
    body = [style]
    if label:
        body.append(
            f'<text x="{w / 2:.0f}" y="13" font-size="12" text-anchor="middle" '
            f'fill="{p["ink"]}">{escape(label)}</text>'
        )
    body.append(
        f'<rect x="0" y="{top}" width="{w}" height="{w}" rx="5" fill="{p["ink-t5"]}"/>'
    )
    for i, t in enumerate(tiles):
        if t == 0:
            continue
        x, y, s = (
            (i % side) * cell + gap,
            (i // side) * cell + gap + top,
            cell - gap,
        )
        d = abs(i % side - t % side) + abs(i // side - t // side)
        fill = scale[min(d, len(scale) - 1)] if heat else p["primary-t5"]
        ink = max(
            (p["ink"], p["canvas"]),
            key=lambda c: pal.contrast(pal.hex2rgb(c), pal.hex2rgb(fill)),
        )
        body.append(
            f'<g class="{key if i == moved else ""}"><rect x="{x}" y="{y}" '
            f'width="{s}" height="{s}" rx="5" fill="{fill}"/><text x="{x + s / 2:.0f}" '
            f'y="{y + s / 2 + 8:.0f}" font-size="{cell * 0.42:.0f}" text-anchor="middle" '
            f'fill="{ink}">{t}</text></g>'
        )
    if outline:
        body.append(
            f'<rect x="1.5" y="{top + 1.5}" width="{w - 3}" height="{w - 3}" rx="5" '
            f'fill="none" stroke="{outline}" stroke-width="3"/>'
        )
    return "".join(body), w, w + top


def _svg(parts, max_width=None):
    """Boards side by side in one SVG."""
    x, out, height = 0, [], 0
    for body, w, h in parts:
        out.append(f'<g transform="translate({x},0)">{body}</g>')
        x += w + 16
        height = max(height, h)
    width = max(x - 16, 1)
    return svg_page("".join(out), width, height, max_width or width)


# ______________________________________________________________________________
# players


_MOVES = {-1: "L", 1: "R"}


def _moves(states, side):
    """The moves of the blank along a path of boards (U, D, L, R)."""
    out = []
    for a, b in zip(states, states[1:]):
        d = list(b).index(0) - list(a).index(0)
        out.append({-side: "U", side: "D"}.get(d, _MOVES.get(d, "?")))
    return out


_WAYS = {"U": "up", "D": "down", "L": "left", "R": "right"}


def path_svg(result, i, previous=None, duration=0.3):
    """Frame i of the path of a search, laid out as the races: the board
    under the name of the search, the move and the moves so far under it,
    a bar of the moves of the blank (the current one in gold), the legend
    and the step; the last frame, the goal framed in gold, sums up the
    path."""
    from .gridviews import _footer, _text

    p = colors()
    states = result.path or [result.domain.tiles]
    side = result.domain.side
    last = len(states) - 1
    body, w, h = board_svg(
        states[i],
        side,
        previous,
        cell=96,
        outline=p["gold"] if i == last else None,
        duration=duration,
    )
    W = 600
    out = [f'<g transform="translate({(W - w) / 2:.0f},44)">{body}</g>']
    _text(out, p, W / 2, 30, result.algorithm, 20, weight="bold")
    moves = _moves(states, side)
    y = 44 + h + 26
    if i == last:
        line1 = f"the goal, after {last} moves"
        line2 = (f"path cost {result.cost:g}, {result.stats['expanded']} "
                 f"nodes expanded")
    else:
        line1 = ("the start" if i == 0 else
                 f"this move: the blank goes {_WAYS[moves[i - 1]]}")
        line2 = f"so far {i} of {last} moves"
    _text(out, p, W / 2, y, line1)
    _text(out, p, W / 2, y + 22, line2, fill=p["muted"])
    # the moves of the blank as a bar, a cell per move: those made in the
    # primary, the current one in gold, those to come in a tint
    y0, x1, x2 = y + 48, 100, W - 100
    _text(out, p, 24, y0 + 16, "moves", 15, anchor="start")
    cw = (x2 - x1) / max(1, last)
    for k, m in enumerate(moves):
        fill = (p["gold"] if k == i - 1 else
                p["primary-t2"] if k < i else p["ink-t7"])
        x = x1 + k * cw
        out.append(f'<rect x="{x:.1f}" y="{y0}" width="{cw - 1:.1f}" '
                   f'height="20" fill="{fill}"/>')
        if cw >= 13:
            _text(out, p, x + cw / 2, y0 + 15, m, 12)
    _text(out, p, x2 + 8, y0 + 16, f"{i} of {last}", 15, anchor="start")
    legend = [("tile on its goal cell", p["primary-t6"]),
              ("far from it", p["primary"]),
              ("the move just made", p["gold"])]
    line = (f"{result.algorithm}: a solution of {last} moves" if i == last
            else f"move {i} of {last}; U, D, L, R: the blank goes up, "
                 "down, left, right")
    hh = _footer(out, p, legend, y0 + 30 + 22, W, line=line)
    return svg_page("".join(out), W, hh, W)


def path_player(result, speed=1.0):
    """The solution path of a search on a puzzle, one move per step."""
    states = result.path or [result.domain.tiles]

    def render(player, i):
        prev = (
            states[player.shown]
            if player.shown is not None and abs(player.shown - i) == 1
            else None
        )
        return path_svg(result, i, prev)

    return Player(states, render, speed)


class _Replay:
    """The expansions of a search, and OPEN and CLOSED at each of them."""

    def __init__(self, result):
        t = result.trace
        kind, worker, size = t["kind"], t["worker"], t["size"]
        self.result = result
        self.workers = max(1, t.workers)
        ex = np.flatnonzero(kind == EXPAND)
        self.ids, self.worker = t["id"][ex], worker[ex]
        self.g, self.h, self.f = t["g"][ex], t["h"][ex], t["f"][ex]
        # OPEN of each worker after each event (its last push or pop),
        # summed over the workers
        open_at = np.zeros(len(kind), dtype=np.int64)
        pos = np.arange(len(kind))
        for wk in range(self.workers):
            m = ((kind == PUSH) | (kind == POP)) & (worker == wk)
            last = (
                np.maximum.accumulate(np.where(m, pos, -1))
                if len(kind)
                else pos
            )
            open_at += np.where(
                last >= 0, size[np.maximum(last, 0)], 0
            ).astype(np.int64)
        self.open = open_at[ex]
        self.has_open = bool(((kind == PUSH) | (kind == POP)).any())
        # the threshold of the iteration of each expansion (IDA*)
        th = kind == THRESHOLD
        last = (
            np.maximum.accumulate(np.where(th, pos, -1)) if len(kind) else pos
        )
        self.bound = np.where(last >= 0, t["g"][np.maximum(last, 0)], np.nan)[
            ex
        ]
        self.closed = np.arange(1, len(ex) + 1)
        self.n = len(ex)
        # the expansions of each worker so far, at each expansion
        self.count_by = np.cumsum(
            np.eye(self.workers, dtype=np.int64)[self.worker], axis=0
        )

    def board(self, k):
        return self.result.domain.decode(self.ids[min(k, self.n - 1)])


def race_svg(reps, j, k, count, heat=True):
    """Frame j of a race of searches, k expansions per frame (the summary
    on the last frame, j = count - 1): the boards over the whole width, the
    counters of each search, and a bar per search of its expansions so
    far, split by worker for a parallel search; the frame of a board is the
    color of the worker that expands it, gold once the search has
    ended."""
    from .gridviews import _bar_rows, _footer, _text

    p = colors()
    mode = _MODE["mode"]
    side = reps[0].result.domain.side
    W, col = 960, 960 / len(reps)
    cell = 76
    bw = side * cell + 4
    out = []
    summary = j >= count - 1
    e = j * k
    top = max(r.n for r in reps)
    for c, r in enumerate(reps):
        res = r.result
        done = summary or e >= r.n
        m = r.n - 1 if summary else min(e, r.n - 1)
        if done:
            tiles = res.path[-1] if res.path else r.board(r.n - 1)
            outline = p["gold"]
        else:
            tiles = r.board(e)
            outline = (
                pal.side_by_side(r.workers, mode)[r.worker[e]]
                if r.workers > 1
                else None
            )
        body, _, _ = board_svg(tiles, side, cell=cell, heat=heat)
        x0 = c * col + (col - bw) / 2
        out.append(f'<g transform="translate({x0:.0f},44)">{body}</g>')
        if outline:
            # the gold of the goal thicker than the frame of a worker
            sw = 9 if done else 5
            out.append(
                f'<rect x="{x0 + sw / 2:.1f}" y="{44 + sw / 2:.1f}" '
                f'width="{bw - sw}" height="{bw - sw}" rx="5" fill="none" '
                f'stroke="{outline}" stroke-width="{sw}"/>'
            )
        cx = c * col + col / 2
        _text(out, p, cx, 30, res.algorithm, 20, weight="bold")
        y = 44 + bw + 26
        if done and res.solved:
            # the goal, whose g is the cost (IDA* ends at a parent of it)
            g, h = res.cost, 0
        else:
            g, h = r.g[m], r.h[m]
        if summary:
            line1 = f"{r.n} expansions, path cost {res.cost:g}"
            line2 = (f"open list at most {r.open.max()}" if r.has_open
                     else f"{np.count_nonzero(res.trace['kind'] == THRESHOLD)}"
                          " iterations, no open list")
        else:
            line1 = f"expanded {m + 1}" + (", done" if done else "")
            line2 = f"g {g:g}, h {h:g}, f {g + h:g}, " + (
                f"open list {r.open[m]}" if r.has_open
                else f"f bound {r.bound[m]:g}")
        _text(out, p, cx, y, line1)
        _text(out, p, cx, y + 22, line2, fill=p["muted"])
    # the bars of the expansions so far
    bars = pal.stacked(len(reps), mode)
    names, values, cols = [], [], []
    for c, r in enumerate(reps):
        m = r.n if summary else min(e, r.n - 1) + 1
        names.append(r.result.algorithm)
        if r.workers > 1:
            values.append([int(v) for v in r.count_by[m - 1]])
            cols.append(list(pal.side_by_side(r.workers, mode)))
        else:
            values.append(m)
            cols.append(bars[c])
    y = _bar_rows(out, p, names, values, cols, top, 44 + bw + 74, x1=150)
    legend = []
    multi = [r for r in reps if r.workers > 1]
    if multi:
        legend += [(f"worker {wk}", c) for wk, c in enumerate(
            pal.side_by_side(multi[0].workers, mode))]
        legend[0] = (f"{multi[0].result.algorithm}, worker 0", legend[0][1])
    if heat:
        legend += [("tile on its goal cell", p["primary-t6"]),
                   ("far from it", p["primary"])]
    legend += [("the goal", p["gold"])]
    if summary:
        line = "summary: " + ", ".join(
            f"{r.result.algorithm} {r.n}" for r in reps) + " expansions"
    else:
        line = f"frame {j} of {count - 2}, {k} expansions per frame"
    h = _footer(out, p, legend, y + 22, W, line=line)
    return svg_page("".join(out), W, h, W)


def race_player(results, frames=100, speed=8.0, heat=True):
    """The searches of results side by side: frame j shows, for each, the
    state of its expansion j * k (k chosen so that the longest search takes
    the given number of frames), with its counters and a bar of its
    expansions so far, and a last frame sums them up [see race_svg()]."""
    reps = [_Replay(r) for r in results]
    longest = max(r.n for r in reps)
    k = max(1, -(-longest // frames))
    count = -(-longest // k) + 2
    return Player(
        list(range(count)),
        lambda player, j: race_svg(reps, j, k, count, heat),
        speed,
    )


# ______________________________________________________________________________
# charts


def depth_chart(results, ax=None):
    """The nodes expanded per depth g, a bar per search and depth (for a
    parallel search stacked by worker)."""
    import matplotlib.pyplot as plt

    pal.use_matplotlib(_MODE["mode"])
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 3.4), layout="constrained")
    names = [r.algorithm for r in results]
    sc = series_colors(names)
    width = 0.8 / len(results)
    for i, r in enumerate(results):
        e = r.trace.of("expand")
        g = e["g"].astype(int)
        depths = np.arange(g.max() + 1)
        x = depths + (i - (len(results) - 1) / 2) * width
        if r.trace.workers > 1:
            # the workers stacked one above the other: a scale
            cs = pal.stacked(r.trace.workers, _MODE["mode"])
            bottom = np.zeros(len(depths))
            for wk in range(r.trace.workers):
                c = np.bincount(g[e["worker"] == wk], minlength=len(depths))
                ax.bar(
                    x,
                    c,
                    width,
                    bottom=bottom,
                    color=cs[wk],
                    label=f"{r.algorithm} worker {wk}",
                )
                bottom += c
        else:
            ax.bar(
                x,
                np.bincount(g, minlength=len(depths)),
                width,
                color=sc[r.algorithm],
                label=r.algorithm,
            )
    ax.set_xlabel("depth g")
    ax.set_ylabel("expansions")
    ax.legend(
        ncol=3, fontsize=8, loc="lower center", bbox_to_anchor=(0.5, 1.0)
    )
    return ax


def growth_chart(results, ax=None):
    """OPEN and CLOSED along the expansions, a line each per search (CLOSED
    dashed); IDA* keeps no CLOSED, and its OPEN is the path."""
    import matplotlib.pyplot as plt

    pal.use_matplotlib(_MODE["mode"])
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 3.4), layout="constrained")
    sc = series_colors([r.algorithm for r in results])
    for r in results:
        rep = _Replay(r)
        x = np.arange(1, rep.n + 1)
        c = sc[r.algorithm]
        if rep.has_open:
            y = np.where(rep.open > 0, rep.open, np.nan)
            ax.plot(x, y, color=c, label=f"{r.algorithm} OPEN")
        if r.algorithm != "IDA*":
            ax.plot(
                x,
                rep.closed,
                color=c,
                linestyle="--",
                label=f"{r.algorithm} CLOSED",
            )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("expansions")
    ax.set_ylabel("nodes")
    ax.legend(
        ncol=3, fontsize=8, loc="lower center", bbox_to_anchor=(0.5, 1.0)
    )
    return ax
