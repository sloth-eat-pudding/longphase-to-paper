"""Figure 1(d) drafts between the detailed and the high-level versions: each confirmed component gets a
small picture and two to three words, no math.
  1 LOH (b): BAF restored in LOH segments
  2 Phasing (c): haplotype BAF
  3 tumor DNA fraction from the LOH peak -> bounded purity x ploidy search
Illustrative only. Usage: python fig1d_balanced_options.py <Figure_1 300-dpi render>
"""
import os
import sys
import numpy as np
from matplotlib.patches import Rectangle, FancyArrowPatch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fig1d_small_options import (canvas, rbox, arr, chips, save, in_context, plt, HP1, HP2, BLUE, SOM, TXT, MUTE,
                                 LSOM, HERE)
from fig1d_overview_options import grid, OUT
from fig1d_bounded_options import kde, F0, HALF


def badge(ax, x, y, n, fs=10, r=0.09):
    ax.add_patch(plt.Circle((x, y), r, fc=SOM, ec='none', zorder=8))
    ax.text(x, y - 0.005, str(n), ha='center', va='center', fontsize=fs, color='white', fontweight='bold', zorder=9)


def txt(ax, x, y, t, fs=11, c=TXT, ha='left', bold=False):
    ax.text(x, y, t, ha=ha, va='center', fontsize=fs, color=c, fontweight='bold' if bold else 'normal',
            linespacing=0.95)


def icon_restore(ax, x0, y0, w, h):
    """Segment BAF track; the LOH segment (shaded) is set to the top."""
    rng = np.random.default_rng(7)
    sp = x0 + 0.55 * w
    ax.add_patch(Rectangle((sp, y0), x0 + w - sp, h, fc=LSOM, ec='none', zorder=0))
    xs = np.linspace(x0 + 0.03, sp - 0.03, 9)
    ax.scatter(xs, y0 + 0.3 * h + rng.normal(0, 0.03, xs.size), s=5, color='#9DC3E6', lw=0, zorder=2)
    ax.plot([x0, sp], [y0 + 0.3 * h] * 2, color=BLUE, lw=1.8, solid_capstyle='butt', zorder=3)
    ax.plot([sp, x0 + w], [y0 + 0.92 * h] * 2, color=SOM, lw=2.4, solid_capstyle='butt', zorder=3)
    ax.text((sp + x0 + w) / 2, y0 + 0.4 * h, 'LOH', ha='center', va='center', fontsize=9.5, color=SOM)
    ax.plot([x0, x0 + w], [y0, y0], color='#A6A6A6', lw=0.8)


def icon_phase(ax, x0, y0, w, h):
    """Reads of one phase block split by haplotype."""
    rng = np.random.default_rng(3)
    dy = h / 6
    for i in range(3):
        a, b = x0 + rng.uniform(0, 0.08), x0 + w - rng.uniform(0, 0.08)
        ax.add_patch(Rectangle((a, y0 + h - (i + 1) * dy + 0.01), b - a, dy * 0.62, fc=HP1, ec='none'))
        a, b = x0 + rng.uniform(0, 0.08), x0 + w - rng.uniform(0, 0.08)
        ax.add_patch(Rectangle((a, y0 + h - (i + 4) * dy + 0.01), b - a, dy * 0.62, fc=HP2, ec='none'))
    ax.text(x0 - 0.04, y0 + 0.75 * h, 'HP1', ha='right', va='center', fontsize=9, color=BLUE)
    ax.text(x0 - 0.04, y0 + 0.25 * h, 'HP2', ha='right', va='center', fontsize=9, color='#5A8F38')


def icon_peak(ax, x0, y0, w, h):
    """Distribution over segments; the rightmost (LOH) peak gives the tumor DNA fraction."""
    rng = np.random.default_rng(4)
    g = np.linspace(0, 1, 200)
    fr = np.r_[rng.normal(0.36, 0.08, 40), rng.normal(F0, 0.018, 14)]
    d = kde(fr, np.r_[np.full(40, 0.55), np.full(14, 1.7)], g, 0.035)
    lo, hi = x0 + (F0 - HALF) * w, x0 + (F0 + HALF) * w
    ax.add_patch(Rectangle((lo, y0), hi - lo, h, fc=LSOM, ec='none', zorder=0))
    ax.fill_between(x0 + g * w, y0, y0 + d * h * 0.9, color=HP1, lw=0, zorder=1)
    ax.plot(x0 + g * w, y0 + d * h * 0.9, color=BLUE, lw=1.2, zorder=2)
    ax.plot([x0, x0 + w], [y0, y0], color='#A6A6A6', lw=0.8)
    ax.text((lo + hi) / 2 - 0.1, y0 + 0.62 * h, 'LOH', ha='right', va='center', fontsize=9.5, color=SOM)


# ------------------------------------------------------------------ A: three rows on the left, search on the right
def option_a():
    fig, ax = canvas()
    rows = [(2.82, 1, icon_restore, 'LOH (b)', 'BAF restored'),
            (2.12, 2, icon_phase, 'Phasing (c)', 'haplotype BAF'),
            (1.32, 3, icon_peak, 'Tumor DNA', 'fraction')]
    for y, n, icon, t1, t2 in rows:
        badge(ax, 0.5, y, n)
        icon(ax, 0.92, y - 0.22, 0.62, 0.44)
        txt(ax, 1.62, y + 0.09, t1, bold=True)
        txt(ax, 1.62, y - 0.12, t2, c=MUTE)
    # 1 and 2 feed 3
    ax.plot([2.6, 2.66, 2.66, 2.6], [2.82, 2.82, 2.12, 2.12], color='#A6A6A6', lw=1.1)
    arr(ax, 2.66, 2.12, 2.66, 1.62, c='#A6A6A6', cs='arc3,rad=0')
    arr(ax, 2.6, 1.32, 2.85, 1.32, c=SOM, lw=1.4)
    txt(ax, 3.55, 3.05, 'Bounded search', ha='center', bold=True)
    grid(ax, 3.05, 0.95, 1.12, 1.85, fs=11, dots=(0.09, 0.3))
    chips(ax, 0.45, 0.12, 1.24, 0.44, 0.08, fs=11, names=OUT)
    txt(ax, 0.45, 0.72, 'high fraction: re-phase (c)', fs=10, c=SOM)
    return save(fig, 'fig1d_balanced_A.png')


# ------------------------------------------------------------------ B: three steps in a row, search below
def option_b():
    fig, ax = canvas()
    cols = [(0.45, 1, icon_restore, 'LOH (b)', 'BAF restored'),
            (1.6, 2, icon_phase, 'Phasing (c)', 'haplotype BAF')]
    for x, n, icon, t1, t2 in cols:
        badge(ax, x + 0.05, 3.0, n)
        txt(ax, x + 0.18, 3.0, t1, bold=True)
        icon(ax, x + (0.18 if n == 2 else 0.0), 2.4, 0.85, 0.45)
        txt(ax, x + 0.45, 2.25, t2, c=MUTE, ha='center')
    arr(ax, 1.4, 2.62, 1.6, 2.62, c='#A6A6A6')
    # 3: fraction from the LOH peak
    badge(ax, 2.95, 3.0, 3)
    txt(ax, 3.08, 3.0, 'Tumor DNA fraction', bold=True, fs=10.5)
    icon_peak(ax, 3.05, 2.4, 1.1, 0.45)
    txt(ax, 3.6, 2.25, 'from LOH peak', c=MUTE, ha='center')
    arr(ax, 2.7, 2.62, 2.95, 2.62, c='#A6A6A6')
    # bounded search below, fed by the fraction
    X, Y = grid(ax, 1.05, 0.42, 1.6, 1.36, fs=11, dots=(0.075, 0.3))
    txt(ax, 0.98, 1.95, 'Bounded search', ha='left', bold=True)
    ax.add_patch(FancyArrowPatch((3.55, 2.1), (2.0, 1.84), connectionstyle='arc3,rad=0.15', arrowstyle='-|>',
                                 mutation_scale=10, color=SOM, lw=1.4))
    chips(ax, 3.05, 1.3, 1.12, 0.4, 0.06, vertical=True, fs=10.5, names=OUT)
    txt(ax, 3.61, 0.17, 'high fraction: re-phase (c)', fs=9.5, c=SOM, ha='center')
    return save(fig, 'fig1d_balanced_B.png')


if __name__ == '__main__':
    base = sys.argv[1]
    for fn, tag in ((option_a, 'A'), (option_b, 'B')):
        print(in_context(fn(), base, os.path.join(HERE, f'fig1d_balanced_{tag}_context.png')))
