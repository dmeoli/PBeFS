#!/usr/bin/env python3
"""Write the dark-theme variant of a figure drawn for a white page.

    svg-dark.py in.svg out.svg

Every colour of in.svg (an attribute fill, stroke, stop-color or flood-color,
or the same property inside a style) is mapped in the OKLab space: the
lightness is reversed onto the range of the dark theme (lifting the middle
tones, and spreading the greys apart), so that black text and lines become
light and light fills become dark panels, while hue and chroma are kept, so
that each colour stays recognisable.  Transparent parts
stay transparent, and the figure lies directly on the page.
"""

import math
import re
import sys

# lightness (OKLab) given to white and to black; a coloured tone is mapped
# by the power GAMMA, which lifts the middle tones, a grey one (chroma under
# C_GREY) by an S-curve that K sets in the middle at a quarter of the range,
# which keeps grey text apart from the grey fill under it, never below the
# straight line, so that light tints stay apart from the page, and the tones
# in between by a blend of the two
L_WHITE = 0.27
L_BLACK = 0.93
GAMMA = 0.75
K = 1.0 / 3.0
A = 2.0
C_GREY = 0.08


def _lin(c):
    return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4


def _gam(c):
    c = min(max(c, 0.0), 1.0)
    return 12.92 * c if c <= 0.0031308 else 1.055 * c ** (1 / 2.4) - 0.055


def _to_oklab(r, g, b):
    r, g, b = _lin(r), _lin(g), _lin(b)
    l = (0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b) ** (1 / 3)
    m = (0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b) ** (1 / 3)
    s = (0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b) ** (1 / 3)
    return (0.2104542553 * l + 0.7936177850 * m - 0.0040720468 * s,
            1.9779984951 * l - 2.4285922050 * m + 0.4505937099 * s,
            0.0259040371 * l + 0.7827717662 * m - 0.8086757660 * s)


def _from_oklab(L, a, b):
    l = (L + 0.3963377774 * a + 0.2158037573 * b) ** 3
    m = (L - 0.1055613458 * a - 0.0638541728 * b) ** 3
    s = (L - 0.0894841775 * a - 1.2914855480 * b) ** 3
    return (4.0767416621 * l - 3.3077115913 * m + 0.2309699292 * s,
            -1.2684380046 * l + 2.6097574011 * m - 0.3413193965 * s,
            -0.0041960863 * l - 0.7034186147 * m + 1.7076147010 * s)


def _in_gamut(rgb):
    return all(-1e-4 <= c <= 1 + 1e-4 for c in rgb)


def dark(r, g, b):
    """Map an sRGB colour (components in [0,1]) to its dark-theme colour."""
    L, a, bb = _to_oklab(r, g, b)
    C, h = math.hypot(a, bb), math.atan2(bb, a)
    t = min(max(1.0 - L, 0.0), 1.0)
    f_col = t ** GAMMA
    f_grey = 0.0 if t <= 0.0 else 1.0 / (1.0 + ((1.0 - t) / t * K) ** A)
    f_grey = max(f_grey, t)
    w = min(C / C_GREY, 1.0)
    L2 = L_WHITE + (L_BLACK - L_WHITE) * (w * f_col + (1.0 - w) * f_grey)
    # the largest chroma, up to the original one, that stays in sRGB
    lo, hi = 0.0, C
    for _ in range(30):
        mid = (lo + hi) / 2
        if _in_gamut(_from_oklab(L2, mid * math.cos(h), mid * math.sin(h))):
            lo = mid
        else:
            hi = mid
    rgb = _from_oklab(L2, lo * math.cos(h), lo * math.sin(h))
    return "#%02x%02x%02x" % tuple(round(_gam(c) * 255) for c in rgb)


NAMED = {"black": (0, 0, 0), "white": (1, 1, 1)}

COLOR = re.compile(
    r"rgb\(\s*([\d.]+)(%?)\s*,\s*([\d.]+)(%?)\s*,\s*([\d.]+)(%?)\s*\)"
    r"|#([0-9a-fA-F]{6}|[0-9a-fA-F]{3})\b|\b(black|white)\b")


def _sub_color(m):
    if m.group(1) is not None:
        comps = []
        for v, pc in ((m.group(1), m.group(2)), (m.group(3), m.group(4)),
                      (m.group(5), m.group(6))):
            comps.append(float(v) / (100.0 if pc else 255.0))
        return dark(*comps)
    if m.group(7) is not None:
        h = m.group(7)
        if len(h) == 3:
            h = "".join(c * 2 for c in h)
        return dark(*(int(h[i:i + 2], 16) / 255.0 for i in (0, 2, 4)))
    return dark(*NAMED[m.group(8)])


PROP = re.compile(
    r'((?:fill|stroke|stop-color|flood-color)\s*(?:=\s*"|:\s*))([^";]+)')


def convert(text):
    return PROP.sub(lambda m: m.group(1) + COLOR.sub(_sub_color, m.group(2)),
                    text)


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: svg-dark.py in.svg out.svg")
    with open(sys.argv[1], encoding="utf-8") as f:
        text = f.read()
    with open(sys.argv[2], "w", encoding="utf-8") as f:
        f.write(convert(text))


if __name__ == "__main__":
    main()
