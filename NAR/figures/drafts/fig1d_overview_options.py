"""Figure 1(d) overview drafts: few words, no math. LOH map + phasing -> tumor DNA fraction ->
bounded purity x ploidy search -> outputs. Illustrative only.
Usage: python fig1d_overview_options.py <Figure_1 300-dpi render>
"""
import os
import sys
import numpy as np
from matplotlib.patches import Polygon, Rectangle, Wedge, FancyArrowPatch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fig1d_small_options import canvas, rbox, arr, chips, save, in_context, plt, HP1, HP2, SOM, TXT, MUTE, LSOM, HERE
from fig1d_novelty_options import loh_icon, phase_icon
from fig1d_bounded_options import p_of, F0, HALF

OUT = ['Tumor DNA\nfraction', 'Ploidy', 'Copy\nnumber']


def grid(ax, ox, oy, aw, ah, fs=11.5, dots=(0.075, 0.33), star=True, labels=True):
    pmin, pmax, smin, smax = 0.1, 1.0, 1.0, 5.0
    X = lambda p: ox + (p - pmin) / (pmax - pmin) * aw
    Y = lambda s: oy + (s - smin) / (smax - smin) * ah
    psi = np.linspace(smin, smax, 120)
    lo, hi = p_of(psi, F0 - HALF), p_of(psi, F0 + HALF)
    ax.add_patch(Polygon(np.c_[np.r_[X(lo), X(hi[::-1])], np.r_[Y(psi), Y(psi[::-1])]], closed=True,
                         fc=LSOM, ec=SOM, lw=1.0, zorder=1))
    for p in np.arange(0.12, 1.0, dots[0]):
        for s in np.arange(1.2, 5.0, dots[1]):
            inside = p_of(s, F0 - HALF) <= p <= p_of(s, F0 + HALF)
            ax.plot(X(p), Y(s), marker='o', ms=2.8 if inside else 2.1, mew=0,
                    color=SOM if inside else '#D0D0D0', zorder=2)
    ax.plot([ox, ox + aw + 0.04], [oy, oy], color=TXT, lw=1.0)
    ax.plot([ox, ox], [oy, oy + ah + 0.04], color=TXT, lw=1.0)
    if labels:
        ax.text(ox + aw / 2, oy - 0.06, 'Purity', ha='center', va='top', fontsize=fs, color=TXT)
        ax.text(ox - 0.06, oy + ah / 2, 'Ploidy', ha='right', va='center', rotation=90, fontsize=fs, color=TXT)
    if star:
        s = 2.9
        ax.plot(X(p_of(s, F0)), Y(s), marker='*', ms=15, color=SOM, mec='white', mew=0.7, zorder=7)
    return X, Y


def fraction_bar(ax, x0, y0, w, h):
    """0-1 bar with the inferred tumor DNA fraction as a narrow window."""
    n = 60
    for i in range(n):
        c = plt.matplotlib.colors.to_rgb(SOM)
        a = i / (n - 1)
        ax.add_patch(Rectangle((x0 + i * w / n, y0), w / n + 0.002, h,
                               fc=(1 - a * (1 - c[0]), 1 - a * (1 - c[1]), 1 - a * (1 - c[2])), ec='none',
                               zorder=1, alpha=0.35))
    ax.add_patch(Rectangle((x0, y0), w, h, fc='none', ec='#A6A6A6', lw=0.8, zorder=2))
    fx = x0 + F0 * w
    ax.add_patch(Rectangle((fx - 0.05 * w, y0 - 0.05), 0.1 * w, h + 0.1, fc=SOM, ec='none', zorder=3))
    ax.text(x0, y0 - 0.05, '0', ha='center', va='top', fontsize=10.5, color=MUTE)
    ax.text(x0 + w, y0 - 0.05, '1', ha='center', va='top', fontsize=10.5, color=MUTE)
    return fx


def label(ax, x, y, t, fs=12, c=TXT, ha='center', bold=False, **kw):
    ax.text(x, y, t, ha=ha, va='center', fontsize=fs, color=c, fontweight='bold' if bold else 'normal',
            linespacing=0.95, **kw)


# ------------------------------------------------------------------ 1: three-step flow
def option1():
    fig, ax = canvas()
    # inputs
    label(ax, 0.88, 2.95, 'LOH', bold=True)
    loh_icon(ax, 0.45, 1.3, 2.45)
    label(ax, 0.88, 1.95, 'Phasing', bold=True)
    phase_icon(ax, 0.45, 1.3, 1.45)
    arr(ax, 1.42, 2.5, 1.66, 2.05)
    arr(ax, 1.42, 1.55, 1.66, 1.9)
    # inferred fraction
    label(ax, 2.2, 2.5, 'Tumor DNA\nfraction', bold=True)
    fraction_bar(ax, 1.75, 1.87, 0.9, 0.2)
    arr(ax, 2.74, 1.97, 2.95, 1.97)
    # bounded search
    label(ax, 3.62, 3.0, 'Bounded search', bold=True)
    grid(ax, 3.12, 1.0, 1.05, 1.8, fs=11, dots=(0.09, 0.3))
    # loop back to phasing
    ax.add_patch(FancyArrowPatch((2.2, 1.72), (1.0, 1.3), connectionstyle='arc3,rad=-0.35', arrowstyle='-|>',
                                 mutation_scale=9, color=SOM, lw=1.1, ls=(0, (3, 2))))
    label(ax, 1.95, 1.15, 'refine', fs=10.5, c=SOM, style='italic')
    chips(ax, 0.45, 0.12, 1.24, 0.46, 0.08, fs=11.5, names=OUT)
    return save(fig, 'fig1d_overview_1.png')


# ------------------------------------------------------------------ 2: search space as the hero
def option2():
    fig, ax = canvas()
    label(ax, 0.8, 2.95, 'LOH', bold=True)
    loh_icon(ax, 0.4, 1.2, 2.5)
    label(ax, 0.8, 2.05, 'Phasing', bold=True)
    phase_icon(ax, 0.4, 1.2, 1.6)
    X, Y = grid(ax, 1.8, 0.7, 1.55, 2.2, fs=12)
    tx, ty = X(p_of(4.6, F0)), Y(4.6)
    arr(ax, 1.3, 2.62, tx - 0.12, ty, c=SOM, lw=1.3, cs='arc3,rad=-0.15')
    arr(ax, 1.3, 1.72, tx - 0.1, ty - 0.15, c=SOM, lw=1.3, cs='arc3,rad=-0.25')
    label(ax, X(p_of(5.0, F0)) + 0.05, 3.08, 'Tumor DNA fraction', fs=11.5, c=SOM, bold=True)
    chips(ax, 3.5, 2.45, 0.75, 0.55, 0.2, vertical=True, fs=10.5, names=OUT)
    return save(fig, 'fig1d_overview_2.png')


# ------------------------------------------------------------------ 3: reads -> tumor share -> search
def option3():
    rng = np.random.default_rng(5)
    fig, ax = canvas()
    label(ax, 0.98, 3.0, 'LOH + phasing', bold=True)
    # chromosome with LOH, reads below split by haplotype
    loh_icon(ax, 0.45, 1.55, 2.45)
    xs = 1.0
    for i in range(5):
        a, b = xs + 0.04 + rng.uniform(0, 0.08), 1.55 - rng.uniform(0, 0.08)
        ax.add_patch(Rectangle((a, 2.15 - i * 0.085), b - a, 0.055, fc=HP1, ec='none'))
    for i in range(1):
        ax.add_patch(Rectangle((xs + 0.08, 1.7 - i * 0.085), 0.42, 0.055, fc=HP2, ec='none'))
    label(ax, 1.28, 1.52, 'normal DNA', fs=10.5, c=MUTE)
    for i in range(3):
        a, b = 0.45 + rng.uniform(0, 0.06), xs - 0.04 - rng.uniform(0, 0.06)
        ax.add_patch(Rectangle((a, 2.15 - i * 0.085), b - a, 0.055, fc=HP1, ec='none'))
        ax.add_patch(Rectangle((a + 0.03, 1.87 - i * 0.085), b - a - 0.04, 0.055, fc=HP2, ec='none'))
    arr(ax, 1.66, 1.95, 1.84, 1.95)
    # donut of tumor vs normal DNA
    cx, cy, r = 2.3, 1.95, 0.4
    ax.add_patch(Wedge((cx, cy), r, 90 - 360 * F0, 90, width=0.15, fc=SOM, ec='white', lw=1))
    ax.add_patch(Wedge((cx, cy), r, 90, 90 + 360 * (1 - F0), width=0.15, fc='#D9D9D9', ec='white', lw=1))
    label(ax, cx, 2.6, 'Tumor DNA\nfraction', bold=True)
    arr(ax, 2.78, 1.95, 2.96, 1.95)
    label(ax, 3.62, 3.0, 'Bounded search', bold=True)
    grid(ax, 3.12, 1.0, 1.05, 1.8, fs=11, dots=(0.09, 0.3))
    chips(ax, 0.45, 0.12, 1.24, 0.46, 0.08, fs=11.5, names=OUT)
    return save(fig, 'fig1d_overview_3.png')


if __name__ == '__main__':
    base = sys.argv[1]
    for i, fn in enumerate((option1, option2, option3), 1):
        print(in_context(fn(), base, os.path.join(HERE, f'fig1d_overview_{i}_context.png')))
