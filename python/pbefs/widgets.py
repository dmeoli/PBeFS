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

from . import EVENT_KINDS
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
    """A color per search: A* in deep violet against IDA* in ochre (the
    baseline), the others by the categorical colors of the palette."""
    p = colors()
    fixed = {"A*": p["deep"], "IDA*": p["ochre"]}
    rest = iter(pal.categorical(len(names) + 2, _MODE["mode"])[1:])
    out = {}
    for n in names:
        out[n] = fixed.get(n) or next(
            c for c in rest if c not in fixed.values()
        )
    return out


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


def path_player(result, speed=2.0):
    """The solution path of a search on a puzzle, one move per step."""
    states = result.path or [result.domain.tiles]
    side = result.domain.side

    def render(player, i):
        prev = (
            states[player.shown]
            if player.shown is not None and abs(player.shown - i) == 1
            else None
        )
        body = board_svg(
            states[i],
            side,
            prev,
            outline=colors()["gold"] if i == len(states) - 1 else None,
        )
        cap = (
            f"{result.algorithm}: move {i} of {len(states) - 1}, cost {result.cost:g}, "
            f"{result.stats['expanded']} nodes expanded"
        )
        return _svg([body]) + f"<div>{escape(cap)}</div>"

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

    def board(self, k):
        return self.result.domain.decode(self.ids[min(k, self.n - 1)])


def race_player(results, frames=200, speed=4.0, heat=True):
    """The searches of results side by side: frame j shows, for each, the
    state of its expansion j * k (k chosen so that the longest search takes
    the given number of frames), framed by the color of the worker that
    expanded it for HDA*, and, once a search has ended, its goal framed in
    gold."""
    reps = [_Replay(r) for r in results]
    longest = max(r.n for r in reps)
    k = max(1, -(-longest // frames))
    count = -(-longest // k) + 1
    p = colors()
    side = results[0].domain.side

    def render(player, j):
        parts, caps = [], []
        for r in reps:
            e = j * k
            done = e >= r.n
            res = r.result
            if done:
                tiles = res.path[-1] if res.path else r.board(r.n - 1)
                outline = p["gold"]
            else:
                tiles = r.board(e)
                outline = (
                    pal.categorical(r.workers, _MODE["mode"])[r.worker[e]]
                    if r.workers > 1
                    else None
                )
            parts.append(
                board_svg(
                    tiles,
                    side,
                    outline=outline,
                    heat=heat,
                    label=res.algorithm,
                )
            )
            m = min(e, r.n - 1)
            frontier = (
                f"OPEN {r.open[m]}" if r.has_open else f"bound {r.bound[m]:g}"
            )
            caps.append(
                f"<td style='padding:0 10px'><b>{escape(res.algorithm)}</b><br>"
                f"expanded {m + 1}"
                + (" (done)" if done else "")
                + f"<br>g {r.g[m]:g}, h {r.h[m]:g}, f {r.f[m]:g}<br>{frontier}</td>"
            )
        legend = ""
        multi = [r for r in reps if r.workers > 1]
        if multi:
            cs = pal.categorical(multi[0].workers, _MODE["mode"])
            legend = "workers: " + " ".join(
                f"<span style='display:inline-block;width:10px;height:10px;background:{c};"
                f"margin:0 3px 0 8px'></span>{i}"
                for i, c in enumerate(cs)
            )
        return (
            _svg(parts)
            + f"<table style='color:{p['ink']}'><tr>{''.join(caps)}</tr></table>"
            + f"<div style='color:{p['muted']}'>frame {j} of {count - 1}, "
            f"{k} expansions per frame. {legend}</div>"
        )

    return Player(list(range(count)), render, speed)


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
            cs = pal.categorical(r.trace.workers, _MODE["mode"])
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
