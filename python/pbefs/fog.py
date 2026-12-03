"""A robot in the fog, and walls added by a click: the incremental
searches of PBeFS against A* from scratch, drawn as the views of
:mod:`pbefs.gridviews`.

    fog_walk        a robot that sees only the cells near it walks to its
                    goal, replanning at each step with each search
    FogWalk         the steps of a walk, with the result of each search
    fog_player      the walk replayed step by step, a panel per search
    wall_editor     a grid where a click adds or removes a wall, and LPA*
                    repairs its search while A* starts again

The robot assumes free every cell it has not seen (the free-space
assumption of Koenig and Likhachev); when it sees a wall, each search is
told of the change and replans. A* expands again the whole region between
the robot and the goal at every step, D* Lite only the cells whose
distance to the goal the new walls have changed. The colors follow
:mod:`pbefs.palette`: the panels side by side take the primary and its
complement (the incremental search violet, A* from scratch ochre), the
bars stacked a scale, the planned path the gold cased in the ink, the
fog a tint of the ink.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field

from . import EVENT_KINDS, GraphReplanner, Grid
from . import palette as pal
from .gridviews import _cells, _path, _text
from .widgets import Player, _MODE, colors, svg_page

EXPAND = EVENT_KINDS.index("expand")
UPDATE = EVENT_KINDS.index("update")


@dataclass
class FogStep:
    """A step of a walk: where the robot is, the walls it has just seen,
    and for each search the expansions, the cells whose rhs it set, the
    cost and the path of its solve."""

    robot: tuple
    seen: list
    expanded: list
    updated: list
    cost: list
    paths: list


@dataclass
class FogWalk:
    """A walk of a robot in the fog [see fog_walk()]: the true grid, the
    radius of sight, the names of the searches and the steps."""

    grid: Grid
    radius: int
    names: list
    steps: list = field(default_factory=list)

    def totals(self) -> list:
        """The expansions of each search over the walk."""
        return [sum(len(s.expanded[k]) for s in self.steps)
                for k in range(len(self.names))]

    def agree(self) -> bool:
        """True if at every step all the searches found the same cost."""
        return all(max(s.cost) - min(s.cost) < 1e-9 for s in self.steps)

    def to_json(self) -> str:
        """The walk as JSON, to replay it where it cannot be run (e.g., the
        searches with threads in the browser)."""
        g = self.grid
        return json.dumps({
            "grid": {"rows": g.rows, "start": g.start, "goal": g.goal,
                     "moves": g.moves},
            "radius": self.radius, "names": self.names,
            "steps": [s.__dict__ for s in self.steps],
        })

    @classmethod
    def from_json(cls, text: str) -> "FogWalk":
        d = json.loads(text)
        gd = d["grid"]
        w = cls(Grid(gd["rows"], gd["start"], gd["goal"], gd["moves"]),
                d["radius"], d["names"])
        for s in d["steps"]:
            w.steps.append(FogStep(
                tuple(s["robot"]), [tuple(c) for c in s["seen"]],
                s["expanded"], s["updated"], s["cost"],
                [[tuple(c) for c in p] for p in s["paths"]],
            ))
        return w


def _cells_of(result, kind):
    """The cells (as indices) of the events of a kind, each once, in the
    order of their first event."""
    t = result.trace
    ids = t["id"][t["kind"] == kind]
    seen, out = set(), []
    for i in ids.tolist():
        if i not in seen:
            seen.add(i)
            out.append(i)
    return out


def fog_walk(grid: Grid, algos=("dstarlite", "astar"), radius: int = 2,
             threads: int = 4, max_steps: int = 0) -> FogWalk:
    """The walk of a robot from the start to the goal of the grid, which
    sees the walls within ``radius`` cells (in both directions) and
    assumes free the cells it has not seen; at each step every search of
    ``algos`` (keys of :data:`pbefs.INCREMENTAL` that move with the robot:
    ``dstarlite``, ``hddstarlite``, ``astar``) is told of the walls seen and
    replans, and the robot takes the first move of the path of the first
    one. The costs of the cells are known; only the walls are hidden."""
    if any(a in ("lpa", "hdlpa") for a in algos):
        raise ValueError("LPA* and HD-LPA* keep their start: see "
                         "wall_editor()")
    rows = [r.replace("#", ".").replace("@", ".") for r in grid.rows]
    belief = Grid(rows, grid.start, grid.goal, grid.moves, "h", grid.block)
    reps = [GraphReplanner(belief, a, threads, events=["expand", "update"])
            for a in algos]
    walk = FogWalk(grid, radius, [r.name for r in reps])
    known, robot = set(), tuple(grid.start)
    while True:
        rx, ry = robot
        seen = [
            (x, y)
            for y in range(max(0, ry - radius), min(grid.height,
                                                    ry + radius + 1))
            for x in range(max(0, rx - radius), min(grid.width,
                                                    rx + radius + 1))
            if grid.blocked(x, y) and (x, y) not in known
        ]
        for c in seen:
            known.add(c)
            for r in reps:
                r.set_cell(c, 0)
        res = [r.solve() for r in reps]
        walk.steps.append(FogStep(
            robot, seen,
            [_cells_of(x, EXPAND) for x in res],
            [_cells_of(x, UPDATE) for x in res],
            [x.cost if x.solved else float("inf") for x in res],
            [list(x.path) for x in res],
        ))
        lead = res[0]
        if (not lead.solved or robot == tuple(grid.goal)
                or len(lead.path) < 2
                or (max_steps and len(walk.steps) >= max_steps)):
            return walk
        robot = tuple(lead.path[1])
        for r in reps:
            r.move_to(robot)


def _tint(c, k, p):
    return pal.rgb2hex(pal.mix(pal.hex2rgb(c), pal.pct(k),
                               pal.hex2rgb(p["canvas"])))


def fog_svg(walk: FogWalk, j: int) -> str:
    """Step j of the walk (the summary after the last step): a panel per
    search over the whole width, the fog over the cells the robot has not
    seen, the walls seen in the ink, the cells expanded at that step in
    the color of the search and those whose rhs it only set in a tint of
    it, the trail of the robot dashed, its planned path in gold; under the
    panels the expansions of the step and so far, and a bar per search of
    its expansions so far (the bars stacked, a scale)."""
    p = colors()
    mode = _MODE["mode"]
    g, n = walk.grid, len(walk.names)
    last = len(walk.steps) - 1
    summary = j > last
    s = walk.steps[min(j, last)]
    W, col = 960, 960 / n
    size = min((col - 24) / g.width, 320 / g.height)
    pw, ph = size * g.width, size * g.height
    hues = pal.side_by_side(n, mode)
    bars = pal.stacked(n, mode)
    fog, wall, free = p["ink-t5"], p["ink-t1"], p["canvas"]
    hidden = p["ink-t3"]  # the walls never seen, on the last frame
    rad = walk.radius
    sight = set()
    for t in walk.steps[: min(j, last) + 1]:
        rx, ry = t.robot
        for y in range(max(0, ry - rad), min(g.height, ry + rad + 1)):
            for x in range(max(0, rx - rad), min(g.width, rx + rad + 1)):
                sight.add((x, y))
    trail = [t.robot for t in walk.steps[: min(j, last) + 1]]
    upto = walk.steps[: min(j, last) + 1]
    sofar = [sum(len(t.expanded[k]) for t in upto) for k in range(n)]
    out = []
    for c in range(n):
        x0, y0 = c * col + (col - pw) / 2, 44
        _text(out, p, c * col + col / 2, 30, walk.names[c], 20,
              weight="bold")
        ex = set() if summary else set(s.expanded[c])
        up = set() if summary else set(s.updated[c])
        hot, warm = hues[c], _tint(hues[c], 3, p)

        def fill(x, y, ex=ex, up=up, hot=hot, warm=warm):
            i = y * g.width + x
            seen = (x, y) in sight
            if g.blocked(x, y) and seen:
                return wall
            if i in ex:
                return hot
            if i in up:
                return warm
            if not seen:
                return hidden if g.blocked(x, y) and summary else fog
            return free

        out.append(_cells(g, size, x0, y0, fill))
        if len(trail) > 1:
            pts = " ".join(f"{x0 + (x + 0.5) * size:.1f},"
                           f"{y0 + (y + 0.5) * size:.1f}" for x, y in trail)
            out.append(f'<polyline points="{pts}" fill="none" '
                       f'stroke="{p["muted"]}" stroke-width='
                       f'"{max(1.5, size * 0.2):.1f}" stroke-dasharray='
                       f'"{size * 0.4:.1f},{size * 0.3:.1f}" '
                       f'stroke-linecap="round"/>')
        if not summary and len(s.paths[c]) > 1:
            out.append(_path(g, s.paths[c], size, x0, y0, p["gold"],
                             max(1.5, size * 0.22)))
        for (x, y), label in ((trail[-1], "R"), (tuple(g.goal), "G")):
            cx, cy = x0 + (x + 0.5) * size, y0 + (y + 0.5) * size
            out.append(
                f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{size * 0.7:.1f}" '
                f'fill="{p["ink"]}"/><text x="{cx:.1f}" y="{cy + 4:.1f}" '
                f'font-size="{max(9, size):.0f}" text-anchor="middle" '
                f'fill="{p["canvas"]}">{label}</text>'
            )
        y = y0 + ph + 26
        if summary:
            _text(out, p, c * col + col / 2, y,
                  f"{sofar[c]} expansions in {len(walk.steps)} plans")
        else:
            _text(out, p, c * col + col / 2, y,
                  f"this plan: expanded {len(s.expanded[c])}, rhs set "
                  f"{len(s.updated[c])}")
        _text(out, p, c * col + col / 2, y + 22,
              f"walked {len(trail) - 1} moves" if summary else
              f"so far {sofar[c]}, path cost {s.cost[c]:.4g}",
              fill=p["muted"])
    y0 = 44 + ph + 74
    top = max(1, max(walk.totals()))
    x1, x2 = 190, 760
    for c in range(n):
        y = y0 + c * 30
        _text(out, p, 24, y + 16, walk.names[c], 15, anchor="start")
        wd = (x2 - x1) * sofar[c] / top
        out.append(f'<rect x="{x1}" y="{y}" width="{wd:.1f}" height="20" '
                   f'fill="{bars[c]}"/>')
        _text(out, p, x1 + wd + 8, y + 16, str(sofar[c]), 15,
              anchor="start")
    yl = y0 + n * 30 + 22
    x = 24
    legend = [(f"expanded by {walk.names[c]}", hues[c]) for c in range(n)]
    legend += [("rhs set only", _tint(hues[0], 3, p))]
    if len(sight) < g.width * g.height:
        legend += [("fog", fog), ("wall seen", wall)]
    legend += [("planned path", p["gold"])]
    for label, cc in legend:
        out.append(f'<rect x="{x}" y="{yl - 12}" width="14" height="14" '
                   f'fill="{cc}"/>')
        _text(out, p, x + 20, yl, label, 13, p["muted"], anchor="start")
        x += 34 + 7 * len(label)
    if summary:
        t = walk.totals()
        line = (f"{len(walk.steps)} plans, "
                + ", ".join(f"{walk.names[k]} {t[k]}" for k in range(n)))
        if n == 2 and t[0]:
            line += f" ({walk.names[1]} / {walk.names[0]}: {t[1] / t[0]:.1f})"
    else:
        line = f"step {j} of {last}"
    _text(out, p, W - 24, yl + 26, line, 14, p["muted"], anchor="end")
    return svg_page("".join(out), W, yl + 38, W)


def fog_player(walk: FogWalk, speed: float = 2.0):
    """The walk step by step, a frame per plan and a last frame with the
    totals [see fog_svg()]."""
    return Player(list(range(len(walk.steps) + 1)),
                  lambda player, j: fog_svg(walk, j), speed)


def wall_editor(grid: Grid, algos=("lpa", "astar"), threads: int = 4):
    """The grid as a board of buttons, a click on a free cell adding a wall
    and on a wall removing it; after each click every search of ``algos``
    (``lpa``, ``hdlpa``, ``astar``) solves again, LPA* repairing its last
    search, and the view shows the cells each expanded for that change and
    the counters so far. The start and the goal cannot be blocked."""
    import ipywidgets as w

    p = colors()
    mode = _MODE["mode"]
    reps = [GraphReplanner(grid, a, threads, events=["expand", "update"])
            for a in algos]
    hues = pal.side_by_side(len(reps), mode)
    walls = {(x, y) for y in range(grid.height) for x in range(grid.width)
             if grid.blocked(x, y)}
    totals = [0] * len(reps)
    view = w.HTML()
    log = w.HTML()

    def show():
        res = [r.solve() for r in reps]
        for k, r in enumerate(res):
            totals[k] += r.stats["expanded"]
        rows = ["".join("#" if (x, y) in walls else "."
                        for x in range(grid.width))
                for y in range(grid.height)]
        g = Grid(rows, grid.start, grid.goal, grid.moves)
        walk = FogWalk(g, max(g.width, g.height), [r.name for r in reps])
        walk.steps.append(FogStep(
            tuple(grid.start), [],
            [_cells_of(x, EXPAND) for x in res],
            [_cells_of(x, UPDATE) for x in res],
            [x.cost if x.solved else float("inf") for x in res],
            [list(x.path) for x in res],
        ))
        view.value = fog_svg(walk, 0)
        log.value = "<br>".join(
            f'<span style="color:{hues[k]}">&#9632;</span> '
            f"{reps[k].name}: this change {res[k].stats['expanded']}, "
            f"so far {totals[k]}" for k in range(len(reps)))

    size = max(14, min(26, 520 // max(grid.width, grid.height)))
    buttons = []

    def paint(b, cell):
        b.style.button_color = (p["ink-t1"] if cell in walls
                                else p["gold"] if cell in (grid.start,
                                                           grid.goal)
                                else p["ink-t8"])

    def click(b):
        cell = b.cell
        if cell in (tuple(grid.start), tuple(grid.goal)):
            return
        blocked = cell not in walls
        for r in reps:
            r.set_cell(cell, 0 if blocked else 1)
        (walls.add if blocked else walls.discard)(cell)
        paint(b, cell)
        show()

    for y in range(grid.height):
        for x in range(grid.width):
            b = w.Button(layout=w.Layout(width=f"{size}px",
                                         height=f"{size}px", padding="0",
                                         margin="0"))
            b.cell = (x, y)
            paint(b, b.cell)
            b.on_click(click)
            buttons.append(b)
    board = w.GridBox(buttons, layout=w.Layout(
        grid_template_columns=f"repeat({grid.width}, {size}px)",
        grid_gap="1px", width="max-content"))
    show()
    return w.VBox([w.HBox([board, log]), view])
