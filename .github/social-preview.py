"""GitHub social preview cards (1280x640) for oluies/prima and oluies/noaidi.

Drawn at 2x and downsampled for smooth edges. Everything that matters sits inside the 80 px
safe border GitHub's template asks for.

    uv run --with pillow python -I social.py <prima-out.png> <noaidi-out.png>
"""

import math
import sys

from PIL import Image, ImageDraw, ImageFont

S = 2  # supersampling
W, H = 1280 * S, 640 * S
SAFE = 80 * S

AVENIR = "/System/Library/Fonts/Avenir Next.ttc"
MENLO = "/System/Library/Fonts/Menlo.ttc"

BG_TOP = (11, 21, 36)
BG_BOTTOM = (19, 38, 61)
INK = (236, 241, 247)
MUTED = (150, 168, 190)
FAINT = (58, 84, 115)
ACCENT = (255, 159, 67)


def font(size, index=7, path=AVENIR):
    return ImageFont.truetype(path, size * S, index=index)


def background():
    img = Image.new("RGB", (W, H))
    d = ImageDraw.Draw(img)
    for y in range(H):
        t = y / (H - 1)
        c = tuple(round(a + (b - a) * t) for a, b in zip(BG_TOP, BG_BOTTOM))
        d.line([(0, y), (W, y)], fill=c)
    return img


def chip(d, x, y, label, fill, ink=(255, 255, 255)):
    f = font(24, index=2)
    w = d.textlength(label, font=f)
    padx, h = 18 * S, 46 * S
    d.rounded_rectangle([x, y, x + w + 2 * padx, y + h], radius=h // 2, fill=fill)
    d.text((x + padx, y + h / 2), label, font=f, fill=ink, anchor="lm")
    return x + w + 2 * padx + 12 * S


def left_column(d, title, lines, chips, url):
    x = SAFE + 20 * S
    d.text((x, SAFE + 10 * S), title, font=font(118, index=0), fill=INK)
    y = SAFE + 180 * S
    d.text((x, y), lines[0], font=font(36, index=5), fill=INK)
    d.text((x, y + 52 * S), lines[1], font=font(28, index=7), fill=MUTED)
    # `chips` is a list of rows, so the ports can sit on one line and what checks them on the next.
    cy = y + 120 * S
    for row in chips:
        cx = x
        for label, *colours in row:
            cx = chip(d, cx, cy, label, *colours)
        cy += 58 * S
    d.text((x, H - SAFE - 36 * S), url, font=font(24, index=0, path=MENLO), fill=MUTED)


def prima_graphic(d):
    """A feasible polygon, objective contours, and an iterate path spiralling into the optimum."""
    cx, cy, r = 935 * S, 318 * S, 205 * S
    poly = [(math.cos(a) * r * k + cx, math.sin(a) * r * k + cy)
            for a, k in [(-2.6, 1.0), (-1.4, 0.92), (-0.25, 1.0), (0.8, 0.86), (1.75, 1.0), (2.75, 0.8)]]
    opt = poly[2]
    # Objective contours, perpendicular to a cost direction pointing at the optimum.
    ux, uy = (opt[0] - cx) / r, (opt[1] - cy) / r
    for k in range(-4, 5):
        px, py = cx + ux * k * 48 * S, cy + uy * k * 48 * S
        dx, dy = -uy * 300 * S, ux * 300 * S
        d.line([(px - dx, py - dy), (px + dx, py + dy)], fill=FAINT, width=2 * S)
    d.polygon(poly, outline=(120, 160, 205), fill=(25, 52, 84), width=4 * S)
    # A damped spiral converging on the optimal vertex, as a restarted first-order method does.
    start = (cx - 120 * S, cy + 95 * S)
    pts = []
    n = 46
    for i in range(n + 1):
        t = i / n
        decay = (1 - t) ** 1.6
        ang = 7.5 * math.pi * t
        bx = start[0] + (opt[0] - start[0]) * t
        by = start[1] + (opt[1] - start[1]) * t
        pts.append((bx + math.cos(ang) * 70 * S * decay, by + math.sin(ang) * 55 * S * decay))
    d.line(pts, fill=(255, 200, 140), width=3 * S, joint="curve")
    for i, (px, py) in enumerate(pts[:-1]):
        rad = (3 + 3 * (i / n)) * S
        d.ellipse([px - rad, py - rad, px + rad, py + rad], fill=(255, 210, 160))
    rad = 14 * S
    d.ellipse([opt[0] - rad, opt[1] - rad, opt[0] + rad, opt[1] + rad], fill=ACCENT, outline=INK, width=3 * S)
    d.text((opt[0] + 22 * S, opt[1] - 8 * S), "x*", font=font(30, index=4), fill=ACCENT, anchor="lm")


def noaidi_graphic(d):
    """A small power network: buses, lines with flow arrows, generators and loads."""
    buses = {
        "a": (790, 170), "b": (1000, 150), "c": (1110, 300), "d": (950, 330),
        "e": (790, 360), "f": (880, 495), "g": (1060, 480),
    }
    buses = {k: (x * S, y * S) for k, (x, y) in buses.items()}
    lines = [("a", "b"), ("b", "c"), ("c", "d"), ("a", "d"), ("a", "e"), ("e", "d"),
             ("d", "g"), ("e", "f"), ("f", "g"), ("c", "g")]
    for u, v in lines:
        (x1, y1), (x2, y2) = buses[u], buses[v]
        d.line([(x1, y1), (x2, y2)], fill=(110, 150, 195), width=5 * S)
        # A flow arrowhead at the midpoint.
        mx, my = (x1 + x2) / 2, (y1 + y2) / 2
        ang = math.atan2(y2 - y1, x2 - x1)
        a = 13 * S
        tip = (mx + math.cos(ang) * a, my + math.sin(ang) * a)
        l = (mx + math.cos(ang + 2.5) * a, my + math.sin(ang + 2.5) * a)
        rr = (mx + math.cos(ang - 2.5) * a, my + math.sin(ang - 2.5) * a)
        d.polygon([tip, l, rr], fill=(170, 205, 240))
    generators = {"a": "~", "c": "~", "f": "~"}
    for k, (x, y) in buses.items():
        rad = 20 * S
        if k in generators:
            d.ellipse([x - 30 * S, y - 30 * S, x + 30 * S, y + 30 * S], fill=ACCENT, outline=INK, width=3 * S)
            d.text((x, y), "~", font=font(38, index=0), fill=(30, 30, 30), anchor="mm")
        else:
            d.rectangle([x - rad, y - rad * 0.45, x + rad, y + rad * 0.45], fill=INK)
    d.text((1140 * S, 560 * S), "LOPF · PF · statistics", font=font(22, index=7), fill=MUTED, anchor="rm")


def card(path, title, lines, chips, url, graphic):
    img = background()
    d = ImageDraw.Draw(img)
    graphic(d)
    left_column(d, title, lines, chips, url)
    img.resize((W // S, H // S), Image.LANCZOS).save(path, optimize=True)


SCALA = (222, 56, 49)
SCALAJS = (38, 124, 189)
RUST = (183, 65, 14)
# Python's yellow rather than its blue, which sits too close to Scala.js's beside it.
PYTHON = (255, 212, 59)
PYTHON_INK = (30, 30, 30)
WASM = (101, 79, 240)
DUCKDB = (120, 110, 20)
# The second row: the two further ports and the proofs. Teal, green and magenta, apart from each
# other and from the first row's red, blues, yellow and violet.
CPP = (0, 131, 143)
SPARK = (46, 125, 50)
LEAN = (194, 24, 91)

card(sys.argv[1], "Prima",
     ["Restarted PDHG linear programming", "presolve · duals · modelling layer · MILP"],
     [[("Scala 3", SCALA), ("Scala.js", SCALAJS), ("Rust", RUST), ("Python", PYTHON, PYTHON_INK), ("Wasm", WASM)],
      [("C++17", CPP), ("SPARK Ada", SPARK), ("Lean 4 proofs", LEAN)]],
     "github.com/oluies/prima", prima_graphic)

card(sys.argv[2], "noaidi",
     ["PyPSA on the JVM", "power-system optimisation, ported to Scala 3"],
     [[("Scala 3", SCALA), ("Scala.js", SCALAJS), ("Prima LP", (60, 120, 90))]],
     "github.com/oluies/noaidi", noaidi_graphic)
