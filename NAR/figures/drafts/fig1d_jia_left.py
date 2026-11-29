"""Figure 1(d) option 甲 with a redesigned left part (how the tumor DNA fraction is obtained).
  V1: genome-aligned tracks: LOH map -> haplotype BAF per segment -> distribution of segment DNA fractions
  V2: three rows, each a picture with one caption (no panel references)
Right part (bounded search + integer copy-number inset) is unchanged. Illustrative only.
Usage: python fig1d_jia_left.py <Figure_1 300-dpi render>
"""
import os
import sys
import numpy as np
from matplotlib.patches import Rectangle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fig1d_small_options import canvas, rbox, arr, chips, save, in_context, plt, BLUE, SOM, TXT, MUTE, LSOM, HERE
from fig1d_overview_options import grid
from fig1d_bounded_options import p_of, kde, F0, HALF
from fig1d_novelty_options import loh_icon
from fig1d_ascn_options import lattice
from fig1d_balanced_options import txt, icon_restore, icon_peak

GREEN = '#70AD47'
SEGS = [(0.0, 0.25, 0.5), (0.25, 0.55, 0.65), (0.55, 0.82, 0.89), (0.82, 1.0, 0.5)]   # (start, end, HP1 BAF)
LOH = (0.55, 0.82)


def right_part(ax, src):
    """Bounded search and the integer copy-number check of the best fit (as in option 甲)."""
    txt(ax, 3.64, 3.07, 'Bounded search', ha='center', bold=True)
    X, Y = grid(ax, 3.12, 1.8, 1.06, 1.1, fs=10.5, dots=(0.09, 0.4))
    sx, sy = X(p_of(2.9, F0)), Y(2.9)
    tx, ty = X(p_of(1.6, F0)), Y(1.6)
    arr(ax, src[0], src[1], tx - 0.06, ty, c=SOM, lw=1.4, cs='arc3,rad=-0.25')
    lattice(ax, 3.45, 0.5, 0.72, 0.72)
    arr(ax, sx + 0.12, sy, 4.12, 1.26, c=SOM, lw=1.1, ms=8, cs='arc3,rad=-0.45')
    txt(ax, 3.07, 1.4, 'integer\ncopy number', fs=9.5, c=SOM)


def baf_track(ax, x0, y0, w, h, fs=10):
    """Haplotype-resolved (unfolded) BAF of each segment; LOH segment shaded."""
    ax.add_patch(Rectangle((x0 + LOH[0] * w, y0), (LOH[1] - LOH[0]) * w, h, fc=LSOM, ec='none', zorder=0))
    ax.plot([x0, x0 + w], [y0 + 0.5 * h] * 2, color='#D9D9D9', lw=0.7, ls=(0, (2, 2)), zorder=1)
    for a, b, v in SEGS:
        ax.plot([x0 + a * w, x0 + b * w], [y0 + v * h + 0.012] * 2, color=BLUE, lw=2.4, solid_capstyle='butt')
        ax.plot([x0 + a * w, x0 + b * w], [y0 + (1 - v) * h - 0.012] * 2, color=GREEN, lw=2.4,
                solid_capstyle='butt')
    ax.plot([x0, x0], [y0, y0 + h], color=TXT, lw=0.8)
    ax.text(x0 - 0.05, y0 + h, '1', ha='right', va='center', fontsize=fs - 1, color=MUTE)
    ax.text(x0 - 0.05, y0, '0', ha='right', va='center', fontsize=fs - 1, color=MUTE)
    ax.text(x0 + w + 0.04, y0 + 0.89 * h, 'HP1', fontsize=fs - 0.5, color=BLUE, va='center')
    ax.text(x0 + w + 0.04, y0 + 0.11 * h, 'HP2', fontsize=fs - 0.5, color='#5A8F38', va='center')


def frac_hist(ax, x0, y0, w, h, fs=10.5):
    rng = np.random.default_rng(4)
    g = np.linspace(0, 1, 250)
    fr = np.r_[rng.normal(0.36, 0.08, 40), rng.normal(F0, 0.018, 14)]
    d = kde(fr, np.r_[np.full(40, 0.55), np.full(14, 1.7)], g, 0.035)
    lo, hi = x0 + (F0 - HALF) * w, x0 + (F0 + HALF) * w
    ax.add_patch(Rectangle((lo, y0), hi - lo, h, fc=LSOM, ec='none', zorder=0))
    ax.fill_between(x0 + g * w, y0, y0 + d * h * 0.92, color='#BDD7EE', lw=0, zorder=1)
    ax.plot(x0 + g * w, y0 + d * h * 0.92, color=BLUE, lw=1.3, zorder=2)
    ax.plot([x0, x0 + w], [y0, y0], color=TXT, lw=0.8)
    ax.text(x0, y0 - 0.04, '0', ha='center', va='top', fontsize=fs - 1.5, color=MUTE)
    ax.text(x0 + w, y0 - 0.04, '1', ha='center', va='top', fontsize=fs - 1.5, color=MUTE)
    ax.text(x0 + w / 2, y0 - 0.05, 'Tumor DNA fraction', ha='center', va='top', fontsize=fs, color=TXT)
    return x0 + F0 * w, y0 + 0.92 * h


# ------------------------------------------------------------------ V1: genome-aligned tracks
def v1():
    fig, ax = canvas()
    x0, w = 0.78, 1.8
    # LOH map
    h, gap, yb = 0.075, 0.03, 2.78
    rbox(ax, x0, yb + h + gap, w, h, '#BDD7EE', '#9DC3E6', lw=0.7, r=h / 2)
    plt.rcParams['hatch.color'] = '#A9D18E'
    for a_, b_, hatch in ((0, LOH[0], None), (LOH[0], LOH[1], '//////'), (LOH[1], 1.0, None)):
        rbox(ax, x0 + a_ * w, yb, (b_ - a_) * w, h, 'white' if hatch else '#C5E0B4', '#A9D18E', lw=0.7,
             r=h / 2, hatch=hatch)
    ax.text(x0 + (LOH[0] + LOH[1]) / 2 * w, 3.02, 'LOH', ha='center', va='center', fontsize=10.5, color=SOM,
            fontweight='bold')
    # haplotype BAF per segment
    baf_track(ax, x0, 1.95, w, 0.68)
    ax.text(0.42, 2.29, 'Haplotype BAF', rotation=90, ha='center', va='center', fontsize=10.5, color=TXT)
    # segment DNA fractions; LOH segments form the right-hand peak
    px, py = frac_hist(ax, x0, 1.02, w, 0.62)
    ax.text(0.42, 1.33, 'Segments', rotation=90, ha='center', va='center', fontsize=10.5, color=TXT)
    lx = x0 + (LOH[0] + LOH[1]) / 2 * w
    arr(ax, lx, 1.92, px, py + 0.03, c=SOM, lw=1.0, ms=7, cs='arc3,rad=0')
    right_part(ax, (px + 0.1, py - 0.1))
    chips(ax, 0.45, 0.12, 0.8, 0.46, 0.08, fs=10.5, names=['Tumor DNA\nfraction', 'Ploidy', 'Allele-\nspecific CN'])
    return save(fig, 'fig1d_jia_v1.png')


# ------------------------------------------------------------------ V2: three captioned pictures
def v2():
    fig, ax = canvas()
    rows = [(2.78, 'LOH segments'), (2.05, 'Haplotype BAF'), (1.28, 'Tumor DNA fraction')]
    x0, w = 0.5, 1.45
    loh_icon(ax, x0, x0 + w, rows[0][0] - 0.08, h=0.08, gap=0.03)
    baf_track(ax, x0 + 0.1, rows[1][0] - 0.25, w - 0.1, 0.5, fs=9.5)
    px, py = frac_hist(ax, x0, rows[2][0] - 0.2, w, 0.45, fs=0.1)
    for y, t in rows:
        txt(ax, 2.18, y, t, fs=11, bold=True)
    for ya, yb in ((rows[0][0] - 0.14, rows[1][0] + 0.3), (rows[1][0] - 0.3, rows[2][0] + 0.28)):
        arr(ax, x0 + w / 2, ya, x0 + w / 2, yb, c='#A6A6A6', lw=1.2, ms=8, cs='arc3,rad=0')
    right_part(ax, (2.9, 1.28))
    chips(ax, 0.45, 0.12, 0.8, 0.46, 0.08, fs=10.5, names=['Tumor DNA\nfraction', 'Ploidy', 'Allele-\nspecific CN'])
    return save(fig, 'fig1d_jia_v2.png')


if __name__ == '__main__':
    base = sys.argv[1]
    for fn, tag in ((v1, 'v1'),):
        print(in_context(fn(), base, os.path.join(HERE, f'fig1d_jia_{tag}_context.png')))
