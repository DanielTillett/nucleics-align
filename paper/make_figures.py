#!/usr/bin/env python3
"""Generate the SVG figures for the Nucleics Align v2.1.0 manuscript from the
archived pop-os benchmark measurements (no external dependencies).

Journal style: white ground, Helvetica/Arial (no web fonts, so the PDFs embed
cleanly), the Okabe-Ito colour-blind-safe palette, and a 760-unit width so a
174 mm full-width figure prints its smallest text at about 6.5 pt. Layout and
connectors follow the diagram-design skill: orthogonal elbows (r = 8), arrows
drawn before boxes, fanned attach points, masked labels, 4-unit grid."""
import math
import os

OUT = os.path.join(os.path.dirname(__file__), "figures")
os.makedirs(OUT, exist_ok=True)

SANS = "Helvetica, Arial, 'Liberation Sans', sans-serif"
MONO = "Menlo, Consolas, 'DejaVu Sans Mono', monospace"

# Okabe-Ito palette (Okabe & Ito 2008), plus neutrals
BLUE = "#0072B2"
SKY = "#56B4E9"
GREEN = "#009E73"
ORANGE = "#E69F00"
VERMILLION = "#D55E00"
PURPLE = "#CC79A7"
INK = "#1a1a1a"
MUTED = "#555555"
SOFT = "#767676"
GRID = "#e4e4e4"
AXIS = "#9a9a9a"
PAPER = "#ffffff"


def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def header(slug, w, h, title, desc):
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" '
        f'role="img" aria-labelledby="{slug}-title {slug}-desc">',
        f'  <title id="{slug}-title">{esc(title)}</title>',
        f'  <desc id="{slug}-desc">{esc(desc)}</desc>',
        '  <defs>',
        '    <marker id="arrow" markerWidth="8" markerHeight="6" refX="7" refY="3" orient="auto">',
        f'      <polygon points="0 0, 8 3, 0 6" fill="{MUTED}"/>',
        '    </marker>',
        '  </defs>',
        '  <style>',
        f'    text {{ font-family: {SANS}; fill: {INK}; }}',
        '    .panel { font-size: 14px; font-weight: 700; }',
        '    .name { font-size: 11px; font-weight: 700; }',
        f'    .sub {{ font-size: 9.5px; fill: {MUTED}; }}',
        f'    .tag {{ font-family: {MONO}; font-size: 9px; fill: {MUTED}; }}',
        f'    .edge {{ font-size: 8.5px; fill: {MUTED}; letter-spacing: 0.04em; }}',
        '    .axis { font-size: 10px; font-weight: 700; }',
        f'    .tick {{ font-size: 9.5px; fill: {MUTED}; }}',
        '    .lbl { font-size: 9.5px; }',
        '    .key { font-size: 9.5px; }',
        '  </style>',
        f'  <rect width="{w}" height="{h}" fill="{PAPER}"/>',
    ]


def write(name, s):
    s.append('</svg>\n')
    with open(os.path.join(OUT, name), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(s))


def marker(s, shape, x, y, col, filled=True, r=4.0):
    """One data mark: circle, square or triangle; hollow marks keep a white fill."""
    fill = col if filled else PAPER
    sw = 1.0 if filled else 1.4
    stroke = PAPER if filled else col
    if shape == "circle":
        s.append(f'  <circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
    elif shape == "square":
        d = r * 0.9
        s.append(f'  <rect x="{x-d:.1f}" y="{y-d:.1f}" width="{2*d:.1f}" height="{2*d:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
    else:
        s.append(f'  <polygon points="{x:.1f},{y-r-0.6:.1f} {x-r:.1f},{y+r*0.8:.1f} {x+r:.1f},{y+r*0.8:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')


# ---------------------------------------------------------------- Figure 1

def make_fig1():
    """Global alignment dispatch in needleman_wunsch: which path runs, and
    which paths keep the full-matrix tie-breaking."""
    w, h = 720, 520
    s = header("fig1", w, h, "Nucleics Align global alignment dispatch",
               "How needleman_wunsch routes a sequence pair to bidirectional WFA, the "
               "certified banded or full striped fill, the scalar fill, linear space or "
               "score only, and which paths keep byte-identical Gotoh traceback.")

    # Connectors first, so the boxes sit on top of them
    def path(d, dash=False):
        da = ' stroke-dasharray="5,4"' if dash else ""
        s.append(f'  <path d="{d}" fill="none" stroke="{MUTED}" stroke-width="1.2"{da} marker-end="url(#arrow)"/>')

    def edge_label(x, y, text, anchor="middle"):
        cw = len(text) * 8.5 * 0.62 + 8
        x0 = x - cw / 2 if anchor == "middle" else x
        s.append(f'  <rect x="{x0:.1f}" y="{y-9:.1f}" width="{cw:.1f}" height="12" fill="{PAPER}"/>')
        tx = x if anchor == "middle" else x + 4
        s.append(f'  <text x="{tx:.1f}" y="{y:.1f}" class="edge" text-anchor="{anchor}">{esc(text)}</text>')

    # Input bar (16..112) to each lane
    for y in (68, 172, 372, 468):
        path(f"M 112 {y} H 150")
    path("M 112 276 H 350")
    edge_label(232, 266, "OTHER SCORING")
    # BiWFA: over budget -> band certificate; within budget -> output
    path("M 232 104 V 134")
    edge_label(240, 123, "OVER BUDGET", anchor="start")
    path("M 312 68 H 620 Q 628 68 628 76 V 134")
    edge_label(470, 58, "WITHIN BUDGET")
    # Default matrix path
    path("M 312 172 H 350")
    path("M 520 172 H 550")
    # Scalar fill, linear space and score only -> output (fanned bottom ports)
    path("M 520 276 H 582 Q 590 276 590 268 V 210")
    path("M 312 372 H 620 Q 628 372 628 364 V 210")
    path("M 312 468 H 658 Q 666 468 666 460 V 210")

    def node(x, y, bw, bh, name, subs, tag=None, focal=False, optional=False, store=False):
        stroke = BLUE if focal else (SOFT if optional else INK)
        fill = "#eaf3fa" if focal else ("#f4f4f4" if store else PAPER)
        da = ' stroke-dasharray="4,3"' if optional else ""
        sw = 1.4 if focal else 1.0
        s.append(f'  <rect x="{x}" y="{y}" width="{bw}" height="{bh}" rx="6" fill="{PAPER}"/>')
        s.append(f'  <rect x="{x}" y="{y}" width="{bw}" height="{bh}" rx="6" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{da}/>')
        top = y + 8
        if tag:
            tw = len(tag) * 9 * 0.62 + 8
            s.append(f'  <rect x="{x+8}" y="{top}" width="{tw:.1f}" height="13" rx="2" fill="{PAPER}" stroke="{stroke}" stroke-opacity="0.5" stroke-width="0.8"/>')
            s.append(f'  <text x="{x+12}" y="{top+9.5}" class="tag">{esc(tag)}</text>')
            top += 18
        cx = x + bw / 2
        s.append(f'  <text x="{cx}" y="{top+12}" class="name" text-anchor="middle">{esc(name)}</text>')
        for i, line in enumerate(subs):
            body = esc(line).replace("S_out", 'S<tspan baseline-shift="sub" font-size="7">out</tspan>')
            s.append(f'  <text x="{cx}" y="{top+26+i*12}" class="sub" text-anchor="middle">{body}</text>')

    # Input: one tall bar the lanes leave from
    s.append(f'  <rect x="16" y="32" width="96" height="472" rx="6" fill="#f4f4f4" stroke="{INK}" stroke-width="1"/>')
    s.append(f'  <text x="64" y="256" class="name" text-anchor="middle">Sequence</text>')
    s.append(f'  <text x="64" y="270" class="name" text-anchor="middle">pair</text>')
    s.append(f'  <text x="64" y="286" class="sub" text-anchor="middle">A, B, scoring</text>')

    node(152, 32, 160, 72, "Bidirectional WFA", ["O(s) ring state, work budget"], tag="--wfa", optional=True)
    node(152, 136, 160, 72, "Band probe & certificate", ["trial: WFA or 12-mer guess", "posterior check S_out(b) < L"], focal=True)
    node(352, 136, 168, 72, "Striped compact fill", ["peeled-edge 8/16-bit diff", "1 byte/cell; strips pruned"], focal=True)
    node(352, 240, 168, 72, "Scalar three-matrix fill", ["Gotoh, 12 bytes per cell", "same traceback rule"], store=True)
    node(152, 336, 160, 72, "Linear space", ["Hirschberg / Myers-Miller"], tag="--linear")
    node(152, 432, 160, 72, "Score only", ["banded Myers or WFA score"], tag="--scoreonly")
    node(552, 136, 152, 72, "Optimal result", ["alignment or score;", "matrix paths: same ties"])

    write("fig1_architecture.svg", s)


# ---------------------------------------------------------------- Figure 2

def make_fig2():
    """(a) Nine-configuration ablation on 20 kb DNA; (b) 50 kb comparators,
    wall time against peak RSS."""
    w, h = 760, 436
    s = header("fig2", w, h, "Ablation and 50 kb comparator benchmark",
               "Panel a: median library wall time with min-max range for nine configurations "
               "on 20 kb DNA at 1% and 10% substitution, with peak memory. Panel b: median "
               "wall time against peak memory for exact global aligners on 50 kb DNA.")

    # ---- Panel a
    s.append('  <text x="8" y="20" class="panel">a</text>')
    rows = [
        ("1  Scalar 3-matrix (1t)",   (2901.3, 2893.8, 2906.2), (2990.1, 2982.4, 3009.6), "4,580", "4,580", False),
        ("2  Compact + 32-bit SIMD",  ( 453.9,  452.6,  460.1), ( 439.1,  437.2,  448.3), "386", "386", False),
        ("3  + 8-bit diff. lanes",    ( 130.9,  127.7,  139.2), ( 129.3,  126.9,  132.0), "385", "385", False),
        ("4  + Band (12-mer)",        (  21.6,   20.0,   22.8), (  88.9,   85.6,   92.7), "7.9", "94", False),
        ("5  + Band (WFA probe)",     (  23.3,   22.2,   23.9), (  88.4,   86.7,   92.7), "8.2", "94", False),
        ("6  + 8 threads",            (  22.8,   22.3,   23.8), (  50.2,   49.1,   56.6), "8.3", "94", False),
        ("7  --linear (1t)",          (  36.2,   35.2,   37.6), (  75.0,   73.4,   76.5), "3.1", "3.4", False),
        ("8  --linear (8t)",          (  28.8,   28.3,   30.1), (  44.2,   42.4,   45.1), "3.6", "3.8", False),
        ("9  --wfa BiWFA (1t)",       (   8.6,    7.5,    9.6), ( 120.5,  118.1,  128.8), "2.9", "94†", True),
    ]
    ax0, ax1, ay0 = 140, 300, 48
    pitch = 32
    ay1 = ay0 + pitch * len(rows)
    lmin, lmax = math.log10(5.0), math.log10(5000.0)

    def lx(v):
        return ax0 + (math.log10(v) - lmin) / (lmax - lmin) * (ax1 - ax0)

    for t in (10, 100, 1000):
        x = lx(t)
        s.append(f'  <line x1="{x:.1f}" y1="{ay0}" x2="{x:.1f}" y2="{ay1}" stroke="{GRID}" stroke-width="0.8"/>')
        s.append(f'  <text x="{x:.1f}" y="{ay1+14}" class="tick" text-anchor="middle">{t:,}</text>')
    s.append(f'  <line x1="{ax0}" y1="{ay1}" x2="{ax1}" y2="{ay1}" stroke="{AXIS}" stroke-width="1"/>')
    s.append(f'  <text x="{(ax0+ax1)/2:.1f}" y="{ay1+32}" class="axis" text-anchor="middle">Wall time (ms, log scale)</text>')
    # Peak RSS columns
    s.append(f'  <text x="356" y="{ay0-8}" class="tick" text-anchor="middle">Peak RSS (MiB)</text>')
    s.append(f'  <text x="334" y="{ay0+4}" class="tick" text-anchor="middle">1%</text>')
    s.append(f'  <text x="378" y="{ay0+4}" class="tick" text-anchor="middle">10%</text>')

    for i, (name, a1, a10, r1, r10, fb) in enumerate(rows):
        if i == 6:
            ysep = ay0 + pitch * i + 2
            s.append(f'  <line x1="16" y1="{ysep:.1f}" x2="394" y2="{ysep:.1f}" stroke="{AXIS}" stroke-width="0.8" stroke-dasharray="3,3"/>')
        yc = ay0 + pitch * (i + 0.5) + 4
        s.append(f'  <text x="{ax0-8}" y="{yc+3.5:.1f}" class="lbl" text-anchor="end">{esc(name)}</text>')
        for (med, lo, hi), col, shape, dy, filled in ((a1, BLUE, "circle", -5, True),
                                                      (a10, ORANGE, "square", 5, not fb)):
            y = yc + dy
            s.append(f'  <line x1="{lx(lo):.1f}" y1="{y:.1f}" x2="{lx(hi):.1f}" y2="{y:.1f}" stroke="{col}" stroke-width="1.6"/>')
            marker(s, shape, lx(med), y, col, filled=filled, r=4.0)
        s.append(f'  <text x="334" y="{yc+3.5:.1f}" class="tick" text-anchor="middle">{r1}</text>')
        s.append(f'  <text x="378" y="{yc+3.5:.1f}" class="tick" text-anchor="middle">{esc(r10)}</text>')

    # Legend a, below the axis title
    ly = ay1 + 52
    marker(s, "circle", 40, ly - 3, BLUE)
    s.append(f'  <text x="50" y="{ly}" class="key">1% substitution</text>')
    marker(s, "square", 146, ly - 3, ORANGE)
    s.append(f'  <text x="156" y="{ly}" class="key">10%</text>')
    marker(s, "square", 194, ly - 3, ORANGE, filled=False)
    s.append(f'  <text x="204" y="{ly}" class="key">10%, budget exceeded, fell back (†)</text>')

    # ---- Panel b
    s.append('  <text x="420" y="20" class="panel">b</text>')
    bx0, bx1, by0, by1 = 476, 748, 40, 328
    xmin, xmax = math.log10(10.0), math.log10(8000.0)
    ymin, ymax = math.log10(2.0), math.log10(16000.0)

    def px(v):
        return bx0 + (math.log10(v) - xmin) / (xmax - xmin) * (bx1 - bx0)

    def py(v):
        return by1 - (math.log10(v) - ymin) / (ymax - ymin) * (by1 - by0)

    for t in (10, 100, 1000):
        x = px(t)
        s.append(f'  <line x1="{x:.1f}" y1="{by0}" x2="{x:.1f}" y2="{by1}" stroke="{GRID}" stroke-width="0.8"/>')
        s.append(f'  <text x="{x:.1f}" y="{by1+14}" class="tick" text-anchor="middle">{t:,}</text>')
    for t, lbl in ((4, "4"), (16, "16"), (64, "64"), (256, "256"), (1024, "1,024"), (4096, "4,096")):
        y = py(t)
        s.append(f'  <line x1="{bx0}" y1="{y:.1f}" x2="{bx1}" y2="{y:.1f}" stroke="{GRID}" stroke-width="0.8"/>')
        s.append(f'  <text x="{bx0-6}" y="{y+3.5:.1f}" class="tick" text-anchor="end">{lbl}</text>')
    s.append(f'  <line x1="{bx0}" y1="{by1}" x2="{bx1}" y2="{by1}" stroke="{AXIS}" stroke-width="1"/>')
    s.append(f'  <line x1="{bx0}" y1="{by0}" x2="{bx0}" y2="{by1}" stroke="{AXIS}" stroke-width="1"/>')
    s.append(f'  <text x="{(bx0+bx1)/2:.1f}" y="{by1+32}" class="axis" text-anchor="middle">Median wall time (ms, log scale)</text>')
    ym = (by0 + by1) / 2
    s.append(f'  <text x="432" y="{ym:.1f}" class="axis" text-anchor="middle" transform="rotate(-90 432 {ym:.1f})">Peak RSS (MiB, log scale)</text>')

    # (wall ms, RSS MiB, colour, shape, filled (1 thread), label, anchor, dx, dy)
    pts = [
        (41.8,   3.2,    BLUE,   "circle", True,  "--wfa 1%",          "start",   7,  4),
        (116.8,  4.3,    SKY,    "circle", True,  "--linear 1%",       "start",   7, 11),
        (378.3,  4.7,    SKY,    "square", True,  "--linear 10%",      "start",   7,  4),
        (143.1,  5.6,    SKY,    "square", False, "--linear 10%, 8t",  "start",   7, -6),
        (19.6,   5.4,    ORANGE, "circle", True,  "BiWFA 1%",          "start",   7, -6),
        (894.0,  18.5,   ORANGE, "square", True,  "BiWFA 10%",         "end",    -7,  4),
        (75.5,   120.9,  VERMILLION, "circle", True, "WFA2 high 1%",   "start",   7,  4),
        (5573.6, 9224.9, VERMILLION, "square", True, "WFA2 high 10%",  "end",    -7,  4),
        (2540.0, 2761.9, MUTED,  "circle", True,  "",                  "start",   0,  0),
        (2537.5, 2759.1, MUTED,  "square", True,  "ksw2 1%, 10%",      "end",    -9, -6),
        (199.7,  558.7,  BLUE,   "square", False, "full 10%, 8t",      "start",   7,  4),
    ]
    for vm, vr, col, shape, filled, lbl, anchor, dx, dy in pts:
        x, y = px(vm), py(vr)
        marker(s, shape, x, y, col, filled=filled, r=4.2)
        if lbl:
            s.append(f'  <text x="{x+dx:.1f}" y="{y+dy:.1f}" class="lbl" text-anchor="{anchor}">{esc(lbl)}</text>')

    # Legend b: colour = program, shape = divergence, fill = threads
    ly = by1 + 52
    keys = [(BLUE, "Nucleics Align"), (SKY, "Nucleics --linear"), (ORANGE, "WFA2 BiWFA"),
            (VERMILLION, "WFA2 high"), (MUTED, "ksw2")]
    for k, (col, nm) in enumerate(keys):
        x = 440 + (k % 3) * 108
        yk = ly + (k // 3) * 15
        s.append(f'  <rect x="{x}" y="{yk-8}" width="9" height="9" fill="{col}"/>')
        s.append(f'  <text x="{x+13}" y="{yk}" class="key">{esc(nm)}</text>')
    ly2 = ly + 32
    marker(s, "circle", 444, ly2 - 3, INK)
    s.append(f'  <text x="452" y="{ly2}" class="key">1%</text>')
    marker(s, "square", 480, ly2 - 3, INK)
    s.append(f'  <text x="488" y="{ly2}" class="key">10% substitution</text>')
    marker(s, "circle", 584, ly2 - 3, INK, filled=False)
    s.append(f'  <text x="592" y="{ly2}" class="key">hollow: 8 threads (others 1)</text>')

    write("fig2_ablation_compare.svg", s)


# ---------------------------------------------------------------- Figure 3

def make_fig3():
    """(a) Scaling from 5 kb to 1 Mb; (b) five protein orthologue pairs under
    BLOSUM62 against parasail."""
    w, h = 760, 396
    s = header("fig3", w, h, "Length scaling and protein benchmark",
               "Panel a: wall time against sequence length from 5 kb to 1 Mb for Nucleics Align "
               "and WFA2 BiWFA. Panel b: median CLI wall time on five protein orthologue pairs under "
               "BLOSUM62 for parasail scan, parasail striped, and Nucleics Align.")

    # ---- Panel a
    s.append('  <text x="8" y="20" class="panel">a</text>')
    ax0, ax1, ay0, ay1 = 64, 296, 40, 304
    xmin, xmax = math.log10(4.0), math.log10(1300.0)
    ymin, ymax = math.log10(2.0), math.log10(15000.0)

    def px(v):
        return ax0 + (math.log10(v) - xmin) / (xmax - xmin) * (ax1 - ax0)

    def py(v):
        return ay1 - (math.log10(v) - ymin) / (ymax - ymin) * (ay1 - ay0)

    for xv, xl in ((5, "5k"), (20, "20k"), (50, "50k"), (100, "100k"), (300, "300k"), (1000, "1M")):
        x = px(xv)
        s.append(f'  <line x1="{x:.1f}" y1="{ay0}" x2="{x:.1f}" y2="{ay1}" stroke="{GRID}" stroke-width="0.8"/>')
        s.append(f'  <text x="{x:.1f}" y="{ay1+14}" class="tick" text-anchor="middle">{xl}</text>')
    for yv, yl in ((10, "10 ms"), (100, "100 ms"), (1000, "1 s"), (10000, "10 s")):
        y = py(yv)
        s.append(f'  <line x1="{ax0}" y1="{y:.1f}" x2="{ax1}" y2="{y:.1f}" stroke="{GRID}" stroke-width="0.8"/>')
        s.append(f'  <text x="{ax0-6}" y="{y+3.5:.1f}" class="tick" text-anchor="end">{yl}</text>')
    s.append(f'  <line x1="{ax0}" y1="{ay1}" x2="{ax1}" y2="{ay1}" stroke="{AXIS}" stroke-width="1"/>')
    s.append(f'  <line x1="{ax0}" y1="{ay0}" x2="{ax0}" y2="{ay1}" stroke="{AXIS}" stroke-width="1"/>')
    s.append(f'  <text x="{(ax0+ax1)/2:.1f}" y="{ay1+32}" class="axis" text-anchor="middle">Sequence length (bp, log scale)</text>')
    ym = (ay0 + ay1) / 2
    s.append(f'  <text x="16" y="{ym:.1f}" class="axis" text-anchor="middle" transform="rotate(-90 16 {ym:.1f})">Wall time (log scale)</text>')
    # Repeats change at 100 kb: best of 3 runs below, one run from 100 kb
    xd = px(70.7)
    s.append(f'  <line x1="{xd:.1f}" y1="{ay0}" x2="{xd:.1f}" y2="{ay1}" stroke="{AXIS}" stroke-width="0.8" stroke-dasharray="3,3"/>')
    s.append(f'  <text x="{xd-4:.1f}" y="{ay0+11}" class="tick" text-anchor="end">best of 3</text>')
    s.append(f'  <text x="{xd+4:.1f}" y="{ay0+11}" class="tick">1 run</text>')

    series = [
        # label, colour, dash, points, label y nudge (px)
        ("BiWFA 1%",           ORANGE, "",    [(100, 58.4), (300, 411.8), (1000, 4286.5)], -7),
        ("--linear 1%, 8t",    SKY,    "",    [(5, 7.3), (20, 30.7), (50, 86.9), (100, 206.8), (300, 744.6), (1000, 3964.7)], 4),
        ("full 1%, 8t",        BLUE,   "",    [(5, 5.1), (20, 25.7), (50, 65.8), (100, 161.5), (300, 648.2), (1000, 3062.0)], 8),
        ("--wfa 0.1%",         GREEN,  "5,3", [(100, 7.8), (300, 24.7), (1000, 174.2)], 0),
        ("BiWFA 0.1%",         ORANGE, "5,3", [(100, 5.4), (300, 13.1), (1000, 79.0)], 0),
        ("--wfa 1%",           GREEN,  "",    [(5, 3.0), (20, 10.0), (50, 42.7), (100, 138.4)], 0),
    ]
    for lbl, col, dash, pts, nudge in series:
        d = " ".join(f"{'M' if i == 0 else 'L'} {px(x):.1f} {py(y):.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        s.append(f'  <path d="{d}" fill="none" stroke="{col}" stroke-width="1.8"{da}/>')
        for x, y in pts:
            marker(s, "circle", px(x), py(y), col, r=3.0)
        lx_, ly_ = pts[-1]
        if lbl == "--wfa 1%":
            # its run ends at 100 kb (budget fallback above); label below the 20 kb point
            s.append(f'  <text x="{px(20)+6:.1f}" y="{py(9.5)+16:.1f}" class="lbl">--wfa 1%†</text>')
        else:
            s.append(f'  <text x="{px(lx_)+7:.1f}" y="{py(ly_)+3.5+nudge:.1f}" class="lbl">{esc(lbl)}</text>')
    s.append(f'  <text x="{ax0}" y="{ay1+52}" class="key">Nucleics Align: full, --linear, --wfa; WFA2: BiWFA. Solid 1%, dashed 0.1%.</text>')

    # ---- Panel b: horizontal dot plot, linear time axis
    s.append('  <text x="436" y="20" class="panel">b</text>')
    bx0, bx1, by0 = 548, 744, 40
    pitch = 52
    prots = [
        ("TP53",   "393 / 390 aa",     (2.1, 2.0, 2.4, 2.0, 2.1)),
        ("POLR2A", "1,970 / 1,733 aa", (13.9, 6.1, 5.9, 6.4, 6.5)),
        ("BRCA1",  "1,863 / 1,812 aa", (13.0, 5.9, 5.3, 5.9, 6.2)),
        ("MTOR",   "2,549 / 2,549 aa", (25.1, 9.9, 8.5, 8.6, 6.9)),
        ("ATM",    "3,056 / 3,066 aa", (34.0, 13.2, 10.1, 11.6, 8.8)),
    ]
    by1 = by0 + pitch * len(prots)
    vmax = 36.0

    def qx(v):
        return bx0 + v / vmax * (bx1 - bx0)

    for t in (0, 6, 12, 18, 24, 30, 36):
        x = qx(t)
        s.append(f'  <line x1="{x:.1f}" y1="{by0}" x2="{x:.1f}" y2="{by1}" stroke="{GRID}" stroke-width="0.8"/>')
        s.append(f'  <text x="{x:.1f}" y="{by1+14}" class="tick" text-anchor="middle">{t}</text>')
    s.append(f'  <line x1="{bx0}" y1="{by1}" x2="{bx1}" y2="{by1}" stroke="{AXIS}" stroke-width="1"/>')
    s.append(f'  <line x1="{bx0}" y1="{by0}" x2="{bx0}" y2="{by1}" stroke="{AXIS}" stroke-width="1"/>')
    s.append(f'  <text x="{(bx0+bx1)/2:.1f}" y="{by1+32}" class="axis" text-anchor="middle">Median CLI wall time (ms)</text>')

    progs = [("parasail striped, 1T", VERMILLION, "triangle", True),
             ("parasail scan, 1T", VERMILLION, "triangle", False),
             ("Nucleics full, 1T", BLUE, "circle", True),
             ("Nucleics --linear, 1T", SKY, "circle", True),
             ("Nucleics --linear, 8T", SKY, "circle", False)]
    offs = (-18, -9, 0, 9, 18)
    for i, (name, length, vals) in enumerate(prots):
        yc = by0 + pitch * (i + 0.5)
        if i:
            s.append(f'  <line x1="{bx0}" y1="{by0+pitch*i}" x2="{bx1}" y2="{by0+pitch*i}" stroke="{GRID}" stroke-width="0.8"/>')
        s.append(f'  <text x="{bx0-8}" y="{yc-2:.1f}" class="name" text-anchor="end">{name}</text>')
        s.append(f'  <text x="{bx0-8}" y="{yc+11:.1f}" class="sub" text-anchor="end">{length}</text>')
        for (pn, col, shape, filled), v, dy in zip(progs, vals, offs):
            yy = yc + dy * 0.9
            s.append(f'  <line x1="{bx0}" y1="{yy:.1f}" x2="{qx(v):.1f}" y2="{yy:.1f}" stroke="{col}" stroke-opacity="0.35" stroke-width="1"/>')
            marker(s, shape, qx(v), yy, col, filled=filled, r=3.4)

    ly = by1 + 50
    for idx, (pn, col, shape, filled) in enumerate(progs):
        col_i = idx % 2
        row_i = idx // 2
        x = 440 + col_i * 158
        yy = ly + row_i * 14
        marker(s, shape, x + 4, yy - 3, col, filled=filled, r=3.4)
        s.append(f'  <text x="{x+12}" y="{yy}" class="key">{esc(pn)}</text>')

    write("fig3_scaling_proteins.svg", s)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    print("Generated 3 SVG figures in", OUT)
