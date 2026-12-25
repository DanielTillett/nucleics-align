#!/usr/bin/env python3
# Copyright (c) 2026, Daniel Tillett
# SPDX-License-Identifier: BSD-3-Clause
"""Generate publication-grade figures for the Nucleics Align v2.3.0 manuscript
from archived pop-os benchmark measurements.

- Figure 1 (architecture dispatch diagram): crisp vector SVG converted to PDF/PNG.
- Figures 2 & 3 (quantitative benchmark panels): publication-style matplotlib
  figures adapted from figures4papers templates, exported to PDF, SVG, and
  300-DPI PNG with Okabe-Ito colorblind-safe palette and clean typography.
"""
import math
import os
import shutil
import subprocess

import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from matplotlib.lines import Line2D
import numpy as np

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
os.makedirs(OUT, exist_ok=True)

SANS = "Helvetica, Arial, 'Liberation Sans', sans-serif"
MONO = "Menlo, Consolas, 'DejaVu Sans Mono', monospace"

# Semantic color tokens (better-colors):
# - Graphical series use Okabe-Ito colorblind-safe hues (>=3:1 vs white).
# - All text labels use darkened same-hue accessible tokens (>=4.5:1 WCAG AA vs white).
# - Structural neutrals match the manuscript slate-navy palette (#1E3A5F / #4A607A / #2A2F36).
BLUE = "#0072B2"
NAVY = "#1E3A5F"        # 11.5:1 vs white (matches manuscript slateaccent)
SKY = "#56B4E9"
GREEN = "#009E73"
ORANGE = "#E69F00"
VERMILLION = "#D55E00"
PURPLE = "#CC79A7"

TEXT_BLUE = "#005587"   # 7.9:1 vs white
TEXT_GREEN = "#006B4E"  # 6.5:1 vs white
TEXT_AMBER = "#9A5B00"  # 5.4:1 vs white (accessible text for ORANGE series)
TEXT_VERM = "#B33F00"   # 6.1:1 vs white (accessible text for VERMILLION series)

INK = "#2A2F36"         # 13.5:1 vs white (matches manuscript inkgray)
MUTED = "#4A607A"       # 6.5:1 vs white (matches manuscript slatesub)
SOFT = "#64748B"        # 4.8:1 vs white
GRID = "#E5EBF1"
AXIS = "#4A607A"
PAPER = "#FFFFFF"
ZEBRA = "#F5F7FA"       # matches manuscript slatetint
FOCAL_FILL = "#EDF3F9"  # subtle slate-blue focal tint

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 9.5,
    "axes.edgecolor": AXIS,
    "axes.linewidth": 1.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "xtick.major.width": 0.9,
    "ytick.major.width": 0.9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": PAPER,
    "axes.facecolor": PAPER,
})


def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


# ---------------------------------------------------------------- Figure 1 (SVG)

def make_fig1():
    """Global alignment dispatch in needleman_wunsch: which path runs, and
    which paths keep byte-identical Gotoh tie-breaking."""
    w, h = 740, 520
    s = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" '
        f'role="img" aria-labelledby="fig1-title fig1-desc">',
        '  <title id="fig1-title">Nucleics Align global alignment dispatch</title>',
        '  <desc id="fig1-desc">How needleman_wunsch routes a sequence pair to bidirectional WFA, '
        'the certified banded or full striped fill, the scalar fill, linear space or score only, '
        'and which paths keep byte-identical Gotoh traceback.</desc>',
        '  <defs>',
        '    <marker id="arrow" markerWidth="8" markerHeight="6" refX="7" refY="3" orient="auto">',
        f'      <polygon points="0 0, 8 3, 0 6" fill="{MUTED}"/>',
        '    </marker>',
        '  </defs>',
        '  <style>',
        f'    text {{ font-family: {SANS}; fill: {INK}; }}',
        '    .name { font-size: 11px; font-weight: 700; }',
        f'    .sub {{ font-size: 9.5px; fill: {MUTED}; }}',
        f'    .tag {{ font-family: {MONO}; font-size: 9px; fill: {MUTED}; }}',
        f'    .edge {{ font-size: 8.5px; fill: {MUTED}; letter-spacing: 0.04em; }}',
        '  </style>',
        f'  <rect width="{w}" height="{h}" fill="{PAPER}"/>',
    ]

    def path(d, dash=False):
        da = ' stroke-dasharray="5,4"' if dash else ""
        s.append(f'  <path d="{d}" fill="none" stroke="{MUTED}" stroke-width="1.25"{da} marker-end="url(#arrow)"/>')

    def edge_label(x, y, text, anchor="middle"):
        cw = len(text) * 8.5 * 0.62 + 8
        x0 = x - cw / 2 if anchor == "middle" else x
        s.append(f'  <rect x="{x0:.1f}" y="{y-9:.1f}" width="{cw:.1f}" height="12" fill="{PAPER}"/>')
        tx = x if anchor == "middle" else x + 4
        s.append(f'  <text x="{tx:.1f}" y="{y:.1f}" class="edge" text-anchor="{anchor}">{esc(text)}</text>')

    for y in (68, 172, 372, 468):
        path(f"M 112 {y} H 150")
    path("M 112 276 H 350")
    edge_label(232, 266, "NA_METHOD_FULL / DEBUG")
    path("M 232 104 V 134")
    edge_label(240, 123, "OVER BUDGET", anchor="start")
    path("M 312 68 H 636 Q 644 68 644 76 V 134")
    edge_label(480, 58, "WITHIN BUDGET")
    path("M 312 172 H 350")
    path("M 532 172 H 564")
    path("M 532 276 H 598 Q 606 276 606 268 V 210")
    path("M 312 372 H 636 Q 644 372 644 364 V 210")
    path("M 312 468 H 674 Q 682 468 682 460 V 210")

    def node(x, y, bw, bh, name, subs, tag=None, focal=False, optional=False, store=False):
        stroke = NAVY if focal else (SOFT if optional else INK)
        fill = FOCAL_FILL if focal else (ZEBRA if store else PAPER)
        da = ' stroke-dasharray="4,3"' if optional else ""
        sw = 1.6 if focal else 1.0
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

    s.append(f'  <rect x="16" y="32" width="96" height="472" rx="6" fill="{ZEBRA}" stroke="{INK}" stroke-width="1"/>')
    s.append('  <text x="64" y="256" class="name" text-anchor="middle">Sequence</text>')
    s.append('  <text x="64" y="270" class="name" text-anchor="middle">pair</text>')
    s.append('  <text x="64" y="286" class="sub" text-anchor="middle">A, B, scoring</text>')

    node(152, 32, 160, 72, "Bidirectional WFA", ["cuts (>=0) + O(s) BiWFA", "AVX2/NEON; work budget"], tag="--wfa", optional=True)
    node(152, 136, 160, 72, "Cuts & band certificate", ["strict cuts (>0) or WFA/12-mer", "posterior check S_out(b) < L"], tag="default", focal=True)
    node(352, 136, 180, 72, "Striped compact fill", ["fused peeled-edge 8/16-bit diff", "1 B/cell; checkpoint trigger <=256 MiB"], focal=True)
    node(352, 240, 180, 72, "Scalar three-matrix fill", ["Gotoh, 12 bytes per cell", "same traceback rule"], store=True)
    node(152, 336, 160, 72, "Linear space", ["cuts + parallel Hirschberg", "fused 32-B AVX2/NEON diff8"], tag="--linear", optional=True)
    node(152, 432, 160, 72, "Score only", ["cuts, Myers, or WFA score"], tag="--scoreonly", optional=True)
    node(566, 136, 158, 72, "Optimal result", ["alignment or score;", "matrix paths: same ties"])
    s.append('</svg>\n')

    svg_path = os.path.join(OUT, "fig1_architecture.svg")
    pdf_path = os.path.join(OUT, "fig1_architecture.pdf")
    png_path = os.path.join(OUT, "fig1_architecture.png")
    with open(svg_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(s))
    rsvg = shutil.which("rsvg-convert") or "/opt/homebrew/bin/rsvg-convert"
    subprocess.run([rsvg, "-f", "pdf", "-o", pdf_path, svg_path], check=True)
    subprocess.run([rsvg, "-f", "png", "-d", "300", "-p", "300", "-o", png_path, svg_path], check=True)


# ---------------------------------------------------------------- Figure 2 (matplotlib)

def make_fig2():
    """(a) Nine-configuration ablation on 20 kb DNA; (b) 50 kb comparators,
    wall time against peak RSS (Pareto trade-off)."""
    fig = plt.figure(figsize=(12.8, 5.2), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.05, 1.0], wspace=0.58,
                          left=0.16, right=0.98, top=0.90, bottom=0.20)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    # ---- Panel a: Nine-configuration ablation (20 kb DNA, 5 seeds, pop-os-7fcfa91.txt)
    rows = [
        ("1  Scalar 3-matrix (1T)",   (2718.1, 2715.8, 2722.6), (2824.4, 2817.3, 2831.6), "4,580", "4,580", False),
        ("2  Compact + 32-bit SIMD",  (   2.2,    2.1,    2.3), ( 427.4,  424.4,  433.7), "3.1",   "386",   False),
        ("3  + 8-bit diff. lanes",    (   2.3,    2.2,    2.6), ( 140.5,  140.3,  142.2), "3.1",   "386",   False),
        ("4  + Band (12-mer)",        (   2.2,    2.2,    2.3), (  79.7,   78.5,   82.7), "3.1",   "94",    False),
        ("5  + Band (WFA probe)",     (   2.3,    2.2,    2.4), (  80.7,   79.8,   82.9), "3.1",   "94",    False),
        ("6  + 8 threads",            (   2.3,    2.2,    2.5), (  41.0,   40.6,   43.6), "3.1",   "95",    False),
        ("7  --linear (1T)",          (   2.6,    2.5,    2.7), (  62.4,   62.0,   63.8), "3.1",   "3.6",   False),
        ("8  --linear (8T)",          (   2.4,    2.3,    2.5), (  17.8,   17.3,   18.1), "3.1",   "5.1",   False),
        ("9  --wfa BiWFA (1T)",       (   2.1,    2.0,    2.2), ( 109.8,  108.3,  112.5), "3.1",   "94†",   True),
    ]
    y_pos = np.arange(len(rows))

    ax1.set_xscale("log")
    ax1.set_xlim(1.3, 8500)
    ax1.set_ylim(len(rows) - 0.35, -0.65)
    ax1.xaxis.grid(True, which="major", color=GRID, linewidth=0.8, zorder=0)
    ax1.set_axisbelow(True)

    # Subtle zebra bands
    for i in range(len(rows)):
        if i % 2 == 1:
            ax1.axhspan(i - 0.45, i + 0.45, color=ZEBRA, zorder=0)
    # Separator between cumulative matrix stack (1-6) and alternative modes (7-9)
    ax1.axhline(5.5, color="#999999", linestyle="--", linewidth=0.9, zorder=1)

    for i, (label, (m1, lo1, hi1), (m10, lo10, hi10), r1, r10, fb) in enumerate(rows):
        # 1% (upper)
        ax1.plot([lo1, hi1], [i - 0.16, i - 0.16], color=BLUE, lw=2.0, zorder=2)
        ax1.scatter([m1], [i - 0.16], color=BLUE, edgecolor=PAPER, s=46, marker="o", lw=0.9, zorder=3)
        # 10% (lower)
        ax1.plot([lo10, hi10], [i + 0.16, i + 0.16], color=VERMILLION, lw=2.0, zorder=2)
        if fb:
            ax1.scatter([m10], [i + 0.16], facecolor=PAPER, edgecolor=VERMILLION, s=42, marker="s", lw=1.5, zorder=3)
        else:
            ax1.scatter([m10], [i + 0.16], color=VERMILLION, edgecolor=PAPER, s=42, marker="s", lw=0.9, zorder=3)

        # Peak RSS columns in axes-x / data-y coordinates
        ax1.text(1.06, i, r1, transform=ax1.get_yaxis_transform(), ha="center", va="center", fontsize=8.2, color=MUTED)
        ax1.text(1.18, i, r10, transform=ax1.get_yaxis_transform(), ha="center", va="center", fontsize=8.2,
                 color=INK if i in (6, 7) else MUTED, fontweight="bold" if i == 7 else "normal")

    # Speedup highlight callout for row 8 (--linear 8T at 10%)
    ax1.annotate("159× faster\n(17.8 ms)", xy=(17.8, 7.16), xytext=(210, 7.22),
                 fontsize=8.2, fontweight="bold", color=NAVY, va="center",
                 arrowprops=dict(arrowstyle="-|>", color=NAVY, lw=1.1, shrinkA=2, shrinkB=5))

    # Peak RSS column header
    ax1.text(1.12, -0.82, "Peak RSS (MiB)", transform=ax1.get_yaxis_transform(),
             ha="center", va="bottom", fontsize=8.3, fontweight="bold", color=INK)
    ax1.text(1.06, -0.52, "1%", transform=ax1.get_yaxis_transform(), ha="center", va="bottom", fontsize=8.0, color=TEXT_BLUE, fontweight="bold")
    ax1.text(1.18, -0.52, "10%", transform=ax1.get_yaxis_transform(), ha="center", va="bottom", fontsize=8.0, color=TEXT_VERM, fontweight="bold")

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([r[0] for r in rows], fontsize=8.6, color=INK)
    ax1.tick_params(axis="y", length=0, pad=6)
    ax1.set_xticks([2, 10, 100, 1000])
    ax1.xaxis.set_major_formatter(ticker.FuncFormatter(lambda x, _: f"{int(x):,}"))
    ax1.xaxis.set_minor_locator(ticker.NullLocator())
    ax1.set_xlabel("Median wall time (ms, log scale)", fontsize=9.5, fontweight="bold", color=INK, labelpad=6)
    ax1.text(-0.36, 1.07, "a", transform=ax1.transAxes, fontsize=13.5, fontweight="bold", color=INK, va="top")

    leg1 = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=BLUE, markeredgecolor=PAPER, markersize=7, label="1% sub. (cuts active, 2–9)"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=VERMILLION, markeredgecolor=PAPER, markersize=6.5, label="10% sub."),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=PAPER, markeredgecolor=VERMILLION, markeredgewidth=1.4, markersize=6.5, label="10%, fallback (†)"),
    ]
    ax1.legend(handles=leg1, loc="upper center", bbox_to_anchor=(0.45, -0.17),
               ncol=3, frameon=False, fontsize=8.1, handletextpad=0.35, columnspacing=1.0)

    # ---- Panel b: 50 kb comparators (wall time vs peak RSS)
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(3.8, 12000)
    ax2.set_ylim(1.3, 20000)
    ax2.grid(True, which="major", color=GRID, linewidth=0.8, zorder=0)
    ax2.set_axisbelow(True)

    # Subtle arrow in lower-left indicating better direction (well below 4.4 MiB dots)
    ax2.annotate("Faster & less memory", xy=(4.6, 1.85), xytext=(22.0, 1.85),
                 fontsize=7.8, color=TEXT_GREEN, fontweight="bold", va="center", ha="left",
                 arrowprops=dict(arrowstyle="-|>", color=TEXT_GREEN, lw=1.2))

    # (wall ms, RSS MiB, color, marker, filled (1T), label, (dx, dy) in pts, ha, leader)
    pts = [
        (7.24,   4.4,    GREEN,      "o", True,  "--wfa 1% (1T)",      (-6, 36),  "left",  True),
        (8.00,   4.4,    BLUE,       "o", True,  "default 1% (1T)",    (14, 22),  "left",  True),
        (8.08,   4.4,    SKY,        "o", True,  "--linear 1% (1T)",   (12, -13), "left",  True),
        (281.8,  5.4,    SKY,        "s", True,  "--linear 10% (1T)",  (7, -2),   "left",  False),
        (57.7,   9.3,    SKY,        "s", False, "--linear 10% (8T)",  (8, 2),    "left",  False),
        (131.0,  26.8,   BLUE,       "s", False, "default 10% (8T)",   (-8, 8),   "right", False),
        (18.52,  5.5,    ORANGE,     "o", True,  "BiWFA 1%",           (8, -2),   "left",  False),
        (855.5,  18.5,   ORANGE,     "s", True,  "BiWFA 10%",          (7, 2),    "left",  False),
        (70.8,   121.1,  VERMILLION, "o", True,  "WFA2 high 1%",       (7, 2),    "left",  False),
        (5072.7, 9225.4, VERMILLION, "s", True,  "WFA2 high 10%",      (-8, -2),  "right", False),
        (2359.1, 2762.2, MUTED,      "o", True,  "",                   (0, 0),    "left",  False),
        (2353.0, 2759.7, MUTED,      "s", True,  "ksw2 1%, 10%",       (-8, -5),  "right", False),
    ]
    for vm, vr, col, mk, filled, lbl, (dx, dy), ha, leader in pts:
        if filled:
            ax2.scatter([vm], [vr], color=col, edgecolor=PAPER, s=56, marker=mk, lw=0.9, zorder=4)
        else:
            ax2.scatter([vm], [vr], facecolor=PAPER, edgecolor=col, s=54, marker=mk, lw=1.6, zorder=4)
        if lbl:
            ap = dict(arrowstyle="-", color=SOFT, lw=0.75, shrinkA=2, shrinkB=4) if leader else None
            ax2.annotate(lbl, xy=(vm, vr), xytext=(dx, dy), textcoords="offset points",
                         fontsize=7.9, color=INK, ha=ha, va="center", arrowprops=ap,
                         fontweight="bold" if "linear 10% (8T)" in lbl else "normal")

    ax2.set_xticks([10, 100, 1000])
    ax2.xaxis.set_major_formatter(ticker.FuncFormatter(lambda x, _: f"{int(x):,}"))
    ax2.xaxis.set_minor_locator(ticker.NullLocator())
    ax2.set_yticks([4, 16, 64, 256, 1024, 4096])
    ax2.yaxis.set_major_formatter(ticker.FuncFormatter(lambda y, _: f"{int(y):,}"))
    ax2.yaxis.set_minor_locator(ticker.NullLocator())
    ax2.set_xlabel("Median wall time (ms, log scale)", fontsize=9.5, fontweight="bold", color=INK, labelpad=6)
    ax2.set_ylabel("Peak RSS (MiB, log scale)", fontsize=9.5, fontweight="bold", color=INK, labelpad=4)
    ax2.text(-0.16, 1.07, "b", transform=ax2.transAxes, fontsize=13.5, fontweight="bold", color=INK, va="top")

    leg2 = [
        Line2D([0], [0], marker="s", color="none", markerfacecolor=BLUE, markersize=6.5, label="Nucleics default"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=GREEN, markersize=6.5, label="Nucleics --wfa"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=SKY, markersize=6.5, label="Nucleics --linear"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=ORANGE, markersize=6.5, label="WFA2 BiWFA"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=VERMILLION, markersize=6.5, label="WFA2 high"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=MUTED, markersize=6.5, label="ksw2"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=INK, markersize=6, label="1% sub."),
        Line2D([0], [0], marker="s", color="none", markerfacecolor=INK, markersize=6, label="10% (hollow: 8T)"),
    ]
    ax2.legend(handles=leg2, loc="upper center", bbox_to_anchor=(0.48, -0.17),
               ncol=4, frameon=False, fontsize=7.9, handletextpad=0.35, columnspacing=0.9)

    for ext in ("pdf", "svg", "png"):
        fig.savefig(os.path.join(OUT, f"fig2_ablation_compare.{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- Figure 3 (matplotlib)

def make_fig3():
    """(a) Scaling from 5 kb to 1 Mb; (b) five protein orthologue pairs under
    BLOSUM62 against parasail."""
    fig = plt.figure(figsize=(11.8, 4.9), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.08, 1.0], wspace=0.34,
                          left=0.07, right=0.98, top=0.90, bottom=0.20)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    # ---- Panel a: Scaling 5 kb to 1 Mb (pop-os-7fcfa91-journal.txt)
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(3.8, 3600)
    ax1.set_ylim(1.6, 10000)
    ax1.grid(True, which="major", color=GRID, linewidth=0.8, zorder=0)
    ax1.set_axisbelow(True)

    # Best of 3 vs 1 run divider
    ax1.axvline(70.7, color="#999999", linestyle="--", linewidth=0.9, zorder=1)
    ax1.text(64, 6500, "best of 3", ha="right", va="top", fontsize=7.9, color=MUTED)
    ax1.text(78, 6500, "100–300k: 1 run\n1M 1%: 3 seeds (1T)", ha="left", va="top", fontsize=7.5, color=MUTED)

    series = [
        ("WFA2 BiWFA 1%",    ORANGE, TEXT_AMBER, "-",  [(100, 55.4), (300, 373.8), (1000, 4054.0)], 4054.0),
        ("--linear 1% (1T@1M)", SKY, TEXT_BLUE,  "-",  [(5, 2.5), (20, 4.4), (50, 7.9), (100, 15.4), (300, 49.6), (1000, 175.2)], 310.0),
        ("default 1% (1T@1M)",  BLUE, TEXT_BLUE, "-",  [(5, 2.6), (20, 4.2), (50, 7.8), (100, 14.3), (300, 45.1), (1000, 152.9)], 180.0),
        ("--wfa 1% (1T)",    GREEN,  TEXT_GREEN, "-",  [(5, 2.4), (20, 3.9), (50, 7.1), (100, 12.5), (300, 43.2), (1000, 134.7)], 108.0),
        ("--wfa 0.1% (1T)",  GREEN,  TEXT_GREEN, "--", [(100, 8.4), (300, 28.6), (1000, 88.9)], 64.0),
        ("WFA2 BiWFA 0.1%",  ORANGE, TEXT_AMBER, "--", [(100, 4.6), (300, 12.4), (1000, 76.7)], 38.0),
    ]
    for lbl, col, txt_col, ls, pts, y_lbl in series:
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        ax1.plot(xs, ys, color=col, linestyle=ls, lw=2.0, zorder=3)
        ax1.scatter(xs, ys, color=col, edgecolor=PAPER, s=34, lw=0.8, zorder=4)
        if abs(math.log10(y_lbl) - math.log10(ys[-1])) > 0.04:
            ax1.annotate(lbl, xy=(xs[-1], ys[-1]), xytext=(1320, y_lbl),
                         fontsize=8.0, color=txt_col,
                         fontweight="bold" if lbl in ("--wfa 1% (1T)", "WFA2 BiWFA 1%") else "normal",
                         va="center", ha="left",
                         arrowprops=dict(arrowstyle="-", color=txt_col, alpha=0.55, lw=0.8, shrinkA=2, shrinkB=4))
        else:
            ax1.annotate(lbl, xy=(xs[-1], ys[-1]), xytext=(1320, y_lbl),
                         fontsize=8.0, color=txt_col,
                         fontweight="bold" if lbl in ("--wfa 1% (1T)", "WFA2 BiWFA 1%") else "normal",
                         va="center", ha="left")

    # 29.8x callout bracket between BiWFA 1% and --wfa 1% (matched 1T, 3-seed median) at 1 Mb
    ax1.annotate("", xy=(1000, 155), xytext=(1000, 3600),
                 arrowprops=dict(arrowstyle="<->", color=NAVY, lw=1.2))
    ax1.text(920, 560, "29.8× faster\n(1T paired med.)", ha="right", va="center", fontsize=8.0, fontweight="bold", color=NAVY)

    ax1.set_xticks([5, 20, 50, 100, 300, 1000])
    ax1.set_xticklabels(["5k", "20k", "50k", "100k", "300k", "1M"])
    ax1.xaxis.set_minor_locator(ticker.NullLocator())
    ax1.set_yticks([10, 100, 1000, 10000])
    ax1.set_yticklabels(["10 ms", "100 ms", "1 s", "10 s"])
    ax1.yaxis.set_minor_locator(ticker.NullLocator())
    ax1.set_xlabel("Sequence length (bp, log scale)", fontsize=9.5, fontweight="bold", color=INK, labelpad=6)
    ax1.set_ylabel("Wall time (log scale)", fontsize=9.5, fontweight="bold", color=INK, labelpad=4)
    ax1.text(-0.14, 1.07, "a", transform=ax1.transAxes, fontsize=13.5, fontweight="bold", color=INK, va="top")

    ax1.text(0.5, -0.22, "Solid lines: 1% substitution; dashed lines: 0.1% substitution.",
             transform=ax1.transAxes, ha="center", va="top", fontsize=8.1, color=MUTED)

    # ---- Panel b: Five protein orthologues (BLOSUM62, CLI wall time, pop-os-7fcfa91*.txt)
    prots = [
        ("TP53\n(393 / 390 aa)",       (2.30,  2.08,  2.34,  2.18, 2.29)),
        ("POLR2A\n(1,970 / 1,733 aa)", (13.72, 6.53,  5.55,  5.97, 6.14)),
        ("BRCA1\n(1,863 / 1,812 aa)",  (13.57, 6.43,  5.32,  5.82, 5.89)),
        ("MTOR\n(2,549 / 2,549 aa)",   (24.09, 10.11, 8.01,  7.97, 5.78)),
        ("ATM\n(3,056 / 3,066 aa)",    (34.32, 13.87, 10.78, 10.42, 6.87)),
    ]
    progs = [
        ("parasail striped, 1T", VERMILLION, "^", True),
        ("parasail scan, 1T",    VERMILLION, "^", False),
        ("Nucleics default, 1T", BLUE,       "o", True),
        ("Nucleics --linear, 1T", SKY,       "s", True),
        ("Nucleics --linear, 8T", SKY,       "s", False),
    ]
    offs = np.array([-0.28, -0.14, 0.0, 0.14, 0.28])

    ax2.set_xlim(0, 39.5)
    ax2.set_ylim(len(prots) - 0.4, -0.6)
    ax2.xaxis.grid(True, which="major", color=GRID, linewidth=0.8, zorder=0)
    ax2.set_axisbelow(True)

    for i, (name, vals) in enumerate(prots):
        if i % 2 == 1:
            ax2.axhspan(i - 0.45, i + 0.45, color=ZEBRA, zorder=0)
        for (pn, col, mk, filled), v, dy in zip(progs, vals, offs):
            yy = i + dy
            ax2.plot([0, v], [yy, yy], color=col, alpha=0.45, lw=1.6, zorder=2)
            if filled:
                ax2.scatter([v], [yy], color=col, edgecolor=PAPER, s=40, marker=mk, lw=0.7, zorder=3)
            else:
                ax2.scatter([v], [yy], facecolor=PAPER, edgecolor=col, s=38, marker=mk, lw=1.3, zorder=3)
        # Consistently annotate fastest Nucleics mode and parasail striped on all 4 larger proteins
        best_na = min(vals[2:])
        best_idx = 2 + int(np.argmin(vals[2:]))
        if i >= 1:
            # Offset label slightly right of parasail scan triangle when default is fastest (POLR2A, BRCA1)
            lbl_x = max(vals[best_idx] + 0.9, vals[1] + 1.1) if best_idx == 2 else vals[best_idx] + 0.9
            ax2.text(lbl_x, i + offs[best_idx], f"{best_na + 1e-9:.1f}",
                     fontsize=7.6, fontweight="bold", color=NAVY, va="center", ha="left")
            ax2.text(vals[0] + 0.8, i + offs[0], f"{vals[0]:.1f}",
                     fontsize=7.5, color=TEXT_VERM, va="center", ha="left")

    ax2.set_yticks(np.arange(len(prots)))
    ax2.set_yticklabels([p[0] for p in prots], fontsize=8.4, color=INK)
    ax2.tick_params(axis="y", length=0, pad=6)
    ax2.set_xticks([0, 6, 12, 18, 24, 30, 36])
    ax2.set_xlabel("Median CLI wall time (ms)", fontsize=9.5, fontweight="bold", color=INK, labelpad=6)
    ax2.text(-0.26, 1.07, "b", transform=ax2.transAxes, fontsize=13.5, fontweight="bold", color=INK, va="top")

    leg_b = [
        Line2D([0], [0], marker=mk, color="none",
               markerfacecolor=(col if filled else PAPER),
               markeredgecolor=(PAPER if filled else col),
               markeredgewidth=(0.7 if filled else 1.4),
               markersize=6.8, label=pn)
        for pn, col, mk, filled in progs
    ]
    ax2.legend(handles=leg_b, loc="upper center", bbox_to_anchor=(0.45, -0.17),
               ncol=2, frameon=False, fontsize=8.0, handletextpad=0.35, columnspacing=1.2)

    for ext in ("pdf", "svg", "png"):
        fig.savefig(os.path.join(OUT, f"fig3_scaling_proteins.{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    print("Generated publication figures (PDF, SVG, 300-DPI PNG) in", OUT)
