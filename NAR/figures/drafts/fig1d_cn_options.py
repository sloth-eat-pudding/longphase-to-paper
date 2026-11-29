"""Figure 1(d): 甲 V1 left part, bounded search, and a clearer allele-specific copy number (ASCN) element.
  CN-A: per-haplotype copy-number track whose segments sit on whole-number lines
  CN-B: haplotype copies drawn as bars per segment (e.g. 2 + 1)
Outputs become small tags. Segments match the haplotype-BAF track on the left
(1+1, 2+1, copy-neutral LOH 2+0, 1+1). Illustrative only.
Usage: python fig1d_cn_options.py <Figure_1 300-dpi render>
"""
import os
import sys
import numpy as np
from matplotlib.patches import Rectangle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fig1d_small_options import canvas, rbox, arr, save, in_context, plt, BLUE, SOM, TXT, MUTE, LSOM, LBLU, LGRN, HERE
from fig1d_overview_options import grid
from fig1d_bounded_options import p_of, F0
from fig1d_balanced_options import txt
from fig1d_jia_left import baf_track, frac_hist, LOH, SEGS

GREEN, DGREEN = '#70AD47', '#5A8F38'
CN = [(1, 1), (2, 1), (2, 0), (1, 1)]          # (HP1, HP2) copies per segment, as SEGS


def left_part(ax):
    x0, w = 0.78, 1.8
    h, gap, yb = 0.075, 0.03, 2.8
    rbox(ax, x0, yb + h + gap, w, h, '#BDD7EE', '#9DC3E6', lw=0.7, r=h / 2)
    plt.rcParams['hatch.color'] = '#A9D18E'
    for a, b, hatch in ((0, LOH[0], None), (LOH[0], LOH[1], '//////'), (LOH[1], 1.0, None)):
        rbox(ax, x0 + a * w, yb, (b - a) * w, h, 'white' if hatch else '#C5E0B4', '#A9D18E', lw=0.7, r=h / 2,
             hatch=hatch)
    ax.text(x0 + (LOH[0] + LOH[1]) / 2 * w, 3.05, 'LOH', ha='center', va='center', fontsize=10.5, color=SOM,
            fontweight='bold')
    baf_track(ax, x0, 1.98, w, 0.66)
    ax.text(0.42, 2.31, 'Haplotype BAF', rotation=90, ha='center', va='center', fontsize=10.5, color=TXT)
    px, py = frac_hist(ax, x0, 1.0, w, 0.62)
    ax.text(0.42, 1.31, 'Segments', rotation=90, ha='center', va='center', fontsize=10.5, color=TXT)
    lx = x0 + (LOH[0] + LOH[1]) / 2 * w
    arr(ax, lx, 1.95, px, py + 0.03, c=SOM, lw=1.0, ms=7, cs='arc3,rad=0')
    return px, py


def search_part(ax, src):
    txt(ax, 3.64, 3.07, 'Bounded search', ha='center', bold=True)
    X, Y = grid(ax, 3.12, 1.88, 1.06, 1.05, fs=10.5, dots=(0.09, 0.42))
    sx, sy = X(p_of(2.9, F0)), Y(2.9)
    tx, ty = X(p_of(1.6, F0)), Y(1.6)
    arr(ax, src[0] + 0.1, src[1] - 0.1, tx - 0.06, ty, c=SOM, lw=1.4, cs='arc3,rad=-0.25')
    return sx, sy


def tags(ax, y=0.13):
    """Small output tags in one row."""
    items = [('Tumor DNA fraction', LSOM, SOM), ('Ploidy', LBLU, '#2F5597'), ('Allele-specific CN', LGRN, GREEN)]
    x = 0.45
    for t, fc, ec in items:
        wdt = 0.075 * len(t) + 0.16
        rbox(ax, x, y, wdt, 0.27, fc, ec, lw=0.9, r=0.06)
        ax.text(x + wdt / 2, y + 0.135, t, ha='center', va='center', fontsize=10.5, color=TXT)
        x += wdt + 0.1


# ------------------------------------------------------------------ CN-A: whole-number track
def option_a():
    fig, ax = canvas()
    px, py = left_part(ax)
    sx, sy = search_part(ax, (px, py))
    x0, y0, w, h = 3.2, 0.62, 0.98, 0.74
    Y = lambda c: y0 + c / 3 * h
    for k in range(4):
        ax.plot([x0, x0 + w], [Y(k)] * 2, color='#D9D9D9', lw=0.7, zorder=0)
        ax.text(x0 - 0.05, Y(k), str(k), ha='right', va='center', fontsize=9.5, color=MUTE)
    for (a, b, _), (c1, c2) in zip(SEGS, CN):
        ax.plot([x0 + a * w, x0 + b * w], [Y(c1) + 0.015] * 2, color=BLUE, lw=2.6, solid_capstyle='butt')
        ax.plot([x0 + a * w, x0 + b * w], [Y(c2) - 0.015] * 2, color=GREEN, lw=2.6, solid_capstyle='butt')
    ax.add_patch(Rectangle((x0 + LOH[0] * w, y0), (LOH[1] - LOH[0]) * w, h, fc=LSOM, ec='none', zorder=-1))
    txt(ax, x0 + w / 2, y0 + h + 0.13, 'Copy number', fs=10.5, ha='center', bold=True)
    arr(ax, sx + 0.12, sy - 0.05, x0 + w + 0.04, y0 + 0.62 * h, c=SOM, lw=1.1, ms=8, cs='arc3,rad=-0.2')
    tags(ax)
    return save(fig, 'fig1d_cn_A.png')


# ------------------------------------------------------------------ CN-B: copies drawn as bars
def option_b():
    fig, ax = canvas()
    px, py = left_part(ax)
    sx, sy = search_part(ax, (px, py))
    x0, y0, w = 3.0, 0.62, 1.12
    cw = w / 4
    bh, bg = 0.09, 0.035
    for i, (c1, c2) in enumerate(CN):
        cx = x0 + i * cw
        if i == 2:
            ax.add_patch(Rectangle((cx + 0.01, y0 - 0.04), cw - 0.02, 0.62, fc=LSOM, ec='none', zorder=0))
        k = 0
        for col, ec, n in ((('#BDD7EE', '#9DC3E6', c1)), (('#C5E0B4', '#A9D18E', c2))):
            for _ in range(n):
                rbox(ax, cx + 0.04, y0 + k * (bh + bg), cw - 0.08, bh, col, ec, lw=0.6, r=bh / 2)
                k += 1
        ax.text(cx + cw / 2, y0 - 0.08, f'{c1}+{c2}', ha='center', va='top', fontsize=10, color=TXT)
    txt(ax, x0 + w / 2, y0 + 0.72, 'Copy number', fs=10.5, ha='center', bold=True)
    arr(ax, sx + 0.12, sy - 0.05, x0 + w + 0.04, y0 + 0.42, c=SOM, lw=1.1, ms=8, cs='arc3,rad=-0.45')
    tags(ax)
    return save(fig, 'fig1d_cn_B.png')


if __name__ == '__main__':
    base = sys.argv[1]
    for fn, tag in ((option_a, 'A'), (option_b, 'B')):
        print(in_context(fn(), base, os.path.join(HERE, f'fig1d_cn_{tag}_context.png')))
