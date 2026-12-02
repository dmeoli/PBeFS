"""The colors of the notebooks, computed from one primary by the rules of
the palette of the Beamer theme lamalunga: a canvas tinted by the primary,
the ink a deep shade of it, the accents turned on the artist's (red,
yellow, blue) wheel, golden tints t1..t8 of each color towards the canvas,
and every color for text moved in lightness until it reaches 4.5:1 on the
canvas (3:1 for the colors of graphics only).

The roles in the figures: the tints of the primary for sequential data
(g, h, f, depth, density); the gold only on small details (the current
node, the solution path, the incumbent); for categories, the place of
their marks decides: things side by side (the segments of a bar, the bars
at one abscissa, the workers of a parallel search) alternate the primary
and its complement, the ochre, so that neighbours differ
[see side_by_side()], while things stacked one above the other (the bars
of a list, the layers of a stacked bar) are a scale of the primary
[see stacked()]; categorical() gives the rotations of the primary, for
more categories than these tell apart.
"""

from __future__ import annotations

import colorsys

PHI = (1 + 5**0.5) / 2
PRIMARY = "#7338a8"  # the violet of the site
DARK_CANVAS = "#1a1424"  # the ground of the site in dark mode
GOLD = ("#b59a45", "#6c5920")  # the counter-color, light and dark mode
OCHRE = "#d99600"  # the compared baseline
DEEP = "#4b2e83"  # ours, against the baseline

RGB = tuple

# xcolor's default target wheel (\rangetHsb): artist hue -> RGB hue
_WHEEL = [
    (0, 0),
    (60, 30),
    (120, 60),
    (180, 120),
    (210, 180),
    (240, 240),
    (360, 360),
]

# the rotations of the primary on the wheel, by fraction of a turn
ROTATIONS = {
    "complement": 1 / 2,
    "split-a": 5 / 12,
    "split-b": 7 / 12,
    "triad-a": 1 / 3,
    "triad-b": 2 / 3,
    "analog-a": -1 / 12,
    "analog-b": 1 / 12,
    "tetrad-a": 1 / 4,
    "tetrad-b": 1 / 2,
    "tetrad-c": 3 / 4,
}

WHITE: RGB = (1.0, 1.0, 1.0)
BLACK: RGB = (0.0, 0.0, 0.0)


def hex2rgb(h: str) -> RGB:
    h = h.lstrip("#")
    return tuple(int(h[i : i + 2], 16) / 255 for i in (0, 2, 4))


def rgb2hex(c: RGB) -> str:
    return "#" + "".join(f"{round(max(0, min(1, x)) * 255):02x}" for x in c)


def pct(k: float) -> float:
    """phi^-k, the golden steps of the tints."""
    return PHI ** (-k)


def mix(a: RGB, w: float, b: RGB) -> RGB:
    """xcolor a!(100w)!b"""
    return tuple(w * x + (1 - w) * y for x, y in zip(a, b))


def _interp(h: float, pairs) -> float:
    for (x0, y0), (x1, y1) in zip(pairs, pairs[1:]):
        if x0 <= h <= x1:
            return y0 + (y1 - y0) * (h - x0) / (x1 - x0)
    return h


def rotate(c: RGB, frac: float) -> RGB:
    """The hue of c turned by frac of a turn on the artist's wheel."""
    h, s, v = colorsys.rgb_to_hsv(*c)
    art = _interp(h * 360, [(y, x) for x, y in _WHEEL])
    art = (art + 360 * frac) % 360
    return colorsys.hsv_to_rgb(_interp(art, _WHEEL) / 360, s, v)


def _lin(x: float) -> float:
    return x / 12.92 if x <= 0.04045 else ((x + 0.055) / 1.055) ** 2.4


def luminance(c: RGB) -> float:
    r, g, b = (_lin(x) for x in c)
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def contrast(a: RGB, b: RGB) -> float:
    la, lb = luminance(a), luminance(b)
    return (max(la, lb) + 0.05) / (min(la, lb) + 0.05)


def ensure_contrast(c: RGB, bg: RGB, target: float = 4.5) -> RGB:
    """c moved towards black or white until it reaches target on bg."""
    pole = 0.0 if luminance(bg) > 0.1791 else 1.0
    m = 0.0
    while True:
        out = tuple(x + m * (pole - x) for x in c)
        if contrast(hex2rgb(rgb2hex(out)), bg) >= target or m >= 1:
            return out
        m = min(1.0, m + 0.01)


def palette(primary: str = PRIMARY, mode: str = "light") -> dict:
    """The palette of a primary in light or dark mode, as hex strings:
    canvas, ink, muted, primary, accent (the complement), accent2 (the
    analogous), accent-vivid, gold, ochre, deep, their tints <role>-t1 ..
    <role>-t8, and every rotation of the primary adjusted for graphics."""
    seed = hex2rgb(primary)
    dark = mode == "dark"
    if dark:
        canvas = (
            hex2rgb(DARK_CANVAS)
            if primary == PRIMARY
            else mix(seed, pct(4), BLACK)
        )
        ink = mix(seed, pct(5), WHITE)
    else:
        canvas = mix(seed, pct(8), WHITE)
        ink = mix(seed, pct(3), BLACK)
    col = {
        "canvas": canvas,
        "ink": ink,
        "primary": ensure_contrast(seed, canvas),
        "accent": ensure_contrast(rotate(seed, 1 / 2), canvas),
        "accent2": ensure_contrast(rotate(seed, 1 / 12), canvas),
        "accent-vivid": ensure_contrast(rotate(seed, 1 / 2), canvas, 3.0),
        "muted": ensure_contrast(mix(ink, pct(1), canvas), canvas),
        "gold": hex2rgb(GOLD[1] if dark else GOLD[0]),
        "ochre": hex2rgb(OCHRE),
        "deep": ensure_contrast(hex2rgb(DEEP), canvas, 3.0),
    }
    for name, frac in ROTATIONS.items():
        col[name] = ensure_contrast(rotate(seed, frac), canvas, 3.0)
    out = {k: rgb2hex(v) for k, v in col.items()}
    for name in (
        "primary",
        "accent",
        "accent2",
        "accent-vivid",
        "ink",
        "gold",
    ):
        for k in range(1, 9):
            out[f"{name}-t{k}"] = rgb2hex(mix(col[name], pct(k), canvas))
    return out


def sequential(
    n: int = 8, mode: str = "light", primary: str = PRIMARY
) -> list:
    """n colors of the scale of the primary, from a pale tint to the
    primary itself (the tints t7 .. t1, then the primary; t8 is almost the
    canvas)."""
    p = palette(primary, mode)
    scale = [p[f"primary-t{k}"] for k in range(7, 0, -1)] + [p["primary"]]
    if n >= len(scale):
        return scale
    return [
        scale[round(i * (len(scale) - 1) / max(1, n - 1))] for i in range(n)
    ]


def categorical(n: int, mode: str = "light", primary: str = PRIMARY) -> list:
    """n colors for categories: the primary, then, one at a time, the
    rotation of the primary (or a tint or a shade of it, at 3:1 on the
    canvas) farthest from those chosen in OKLab, in normal vision and
    under protanopia and deuteranopia [see cvd_distance()], preferring in
    this order a distance of at least 8 (times 100), a hue 20 degrees from
    those chosen and a rotation not yet taken; the rotations whose hue is
    within 40 degrees of the gold or of the ochre (the counter-colors of
    the details and of a baseline) are left out."""
    p = palette(primary, mode)
    canvas, ink = hex2rgb(p["canvas"]), hex2rgb(p["ink"])
    pool = []  # (rotation, color)
    away = [_hue(p["gold"]), _hue(p["ochre"])]
    for k in ROTATIONS:
        if min(_hue_gap(_hue(p[k]), h) for h in away) < 40:
            continue
        c = hex2rgb(p[k])
        for v in (
            c,
            mix(c, pct(1.5), canvas),
            mix(c, pct(1), ink),
            mix(c, pct(2), ink),
        ):
            if contrast(hex2rgb(rgb2hex(v)), canvas) >= 3.0:
                pool.append((k, rgb2hex(v)))
    out, used = [p["primary"]], set()
    while len(out) < n and pool:
        hues = [_hue(c) for c in out]

        def score(x):
            d = cvd_distance(out + [x[1]])
            gap = min(_hue_gap(_hue(x[1]), h) for h in hues)
            return (d >= 8, gap >= 20, x[0] not in used, d, -pool.index(x))

        best = max(pool, key=score)
        out.append(best[1])
        used.add(best[0])
        pool.remove(best)
    return out


def side_by_side(
    n: int, mode: str = "light", primary: str = PRIMARY
) -> list:
    """n colors for things that sit side by side (the segments of a bar,
    the workers of a search, the groups of bars at one abscissa): the
    primary and its complement on the artist's wheel alternate, so that
    neighbours differ, and their tints tell apart the ones beyond the
    first two (primary, complement, light primary, light complement, and
    so on). The complement is the ochre of the palette, not the gold,
    which stays the counter-color of the details."""
    p = palette(primary, mode)
    canvas = hex2rgb(p["canvas"])
    hues = (hex2rgb(p["primary"]), hex2rgb(p["ochre"]))
    out = []
    for k in range(n):
        c = hues[k % 2]
        step = k // 2
        if step:
            c = mix(c, pct(step), canvas)
        out.append(rgb2hex(c))
    return out


def stacked(n: int, mode: str = "light", primary: str = PRIMARY) -> list:
    """n colors for things stacked one above the other (the bars of a
    list, the layers of a stacked bar): a scale of the primary from a
    shade of it (towards the ink) to a tint (towards the canvas), the one
    of most contrast with the canvas first."""
    p = palette(primary, mode)
    canvas, ink = hex2rgb(p["canvas"]), hex2rgb(p["ink"])
    base = hex2rgb(p["primary"])
    lo, hi = -1.0, 1.5  # a shade of the primary, then its tints
    out = []
    for k in range(n):
        t = lo + (hi - lo) * k / max(1, n - 1) if n > 1 else 0.0
        if t < 0:
            c = mix(base, 1 - (1 - pct(1)) * -t, ink)
        else:
            c = mix(base, pct(t), canvas) if t > 0 else base
        out.append(rgb2hex(c))
    return out


def alpha(k: float) -> float:
    """The opacity phi^-k of the accents in gold (k from 1 to 5)."""
    return pct(k)


def css(mode: str = "light", primary: str = PRIMARY) -> str:
    """The palette as CSS custom properties."""
    p = palette(primary, mode)
    return ":root {" + " ".join(f"--{k}: {v};" for k, v in p.items()) + "}"


def mpl_style(
    mode: str = "light", primary: str = PRIMARY, stack: bool = False
) -> dict:
    """The rcParams of matplotlib for the palette: canvas, ink, the cycle
    of side_by_side(), or of stacked() with stack, and the sequential
    colormap ``pbefs``."""
    p = palette(primary, mode)
    from cycler import cycler

    return {
        "figure.facecolor": p["canvas"],
        "axes.facecolor": p["canvas"],
        "savefig.facecolor": p["canvas"],
        "axes.edgecolor": p["muted"],
        "axes.labelcolor": p["ink"],
        "text.color": p["ink"],
        "xtick.color": p["muted"],
        "ytick.color": p["muted"],
        "grid.color": p["primary-t6"],
        "axes.grid": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "axes.prop_cycle": cycler(
            color=(stacked if stack else side_by_side)(6, mode, primary)
        ),
        "image.cmap": "pbefs",
    }


def use_matplotlib(
    mode: str = "light", primary: str = PRIMARY, stack: bool = False
) -> None:
    """Registers the colormap ``pbefs`` (the scale of the primary) and sets
    the rcParams of :func:`mpl_style`."""
    import matplotlib as mpl
    from matplotlib.colors import LinearSegmentedColormap

    cmap = LinearSegmentedColormap.from_list(
        "pbefs", sequential(9, mode, primary)
    )
    if "pbefs" in mpl.colormaps:
        mpl.colormaps.unregister("pbefs")
    mpl.colormaps.register(cmap, name="pbefs")
    mpl.rcParams.update(mpl_style(mode, primary, stack))


# the matrices of Machado, Oliveira and Fernandes (2009), severity 1, on
# linear RGB
_CVD = {
    "protanopia": (
        (0.152286, 1.052583, -0.204868),
        (0.114503, 0.786281, 0.099216),
        (-0.003882, -0.048116, 1.051998),
    ),
    "deuteranopia": (
        (0.367322, 0.860646, -0.227968),
        (0.280085, 0.672501, 0.047413),
        (-0.011820, 0.042940, 0.968881),
    ),
}


def oklab(c: RGB) -> RGB:
    r, g, b = (_lin(x) for x in c)
    l = 0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b
    m = 0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b
    s = 0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b
    l, m, s = (max(0.0, x) ** (1 / 3) for x in (l, m, s))
    return (
        0.2104542553 * l + 0.7936177850 * m - 0.0040720468 * s,
        1.9779984951 * l - 2.4285922050 * m + 0.4505937099 * s,
        0.0259040371 * l + 0.7827717662 * m - 0.8086757660 * s,
    )


def _simulate(c: RGB, kind: str) -> RGB:
    lin = [_lin(x) for x in c]
    out = [
        max(0.0, min(1.0, sum(a * x for a, x in zip(row, lin))))
        for row in _CVD[kind]
    ]
    return tuple(
        12.92 * x if x <= 0.0031308 else 1.055 * x ** (1 / 2.4) - 0.055
        for x in out
    )


def _hue(c: str) -> float:
    """The hue of c in OKLCh, in degrees."""
    import math

    _, a, b = oklab(hex2rgb(c))
    return math.degrees(math.atan2(b, a)) % 360


def _hue_gap(x: float, y: float) -> float:
    d = abs(x - y) % 360
    return min(d, 360 - d)


def cvd_distance(colors) -> float:
    """The smallest OKLab distance (times 100) between two of the colors,
    in normal vision and under protanopia and deuteranopia."""
    best = float("inf")
    for kind in (None, "protanopia", "deuteranopia"):
        lab = [
            oklab(_simulate(hex2rgb(c), kind) if kind else hex2rgb(c))
            for c in colors
        ]
        for i in range(len(lab)):
            for j in range(i + 1, len(lab)):
                d = sum((x - y) ** 2 for x, y in zip(lab[i], lab[j])) ** 0.5
                best = min(best, 100 * d)
    return best
