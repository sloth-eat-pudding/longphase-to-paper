"""Figure 1(d) draft with the components confirmed by the author (2026-11-29):
  1 LOH map (panel b)      -> BAF = 1 in LOH segments that AMBER emptied
  2 phase blocks (panel c) -> haplotype-resolved (unfolded) segment BAF
  3 f0 from LOH segments   -> purity x ploidy search bounded to f0 +/- 0.05
  (2x ploidy check not shown.)  Illustrative only.
Usage: python fig1d_confirmed_draft.py <Figure_1 300-dpi render>
"""
import os
import sys
import numpy as np
from matplotlib.patches import Polygon
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fig1d_small_options import canvas, rbox, arr, chips, save, in_context, plt, DARK, SOM, TXT, MUTE, LSOM, HERE
from fig1d_novelty_options import loh_icon, phase_icon
from fig1d_bounded_options import p_of, F0, HALF


def badge(ax, x, y, n, fs=10, r=0.09):
    ax.add_patch(plt.Circle((x, y), r, fc=SOM, ec='none', zorder=8))
    ax.text(x, y - 0.005, str(n), ha='center', va='center', fontsize=fs, color='white', fontweight='bold', zorder=9)


def bounded_grid(ax, ox, oy, aw, ah, psi_best=2.9, fs=12):
    pmin, pmax, smin, smax = 0.1, 1.0, 1.0, 5.0
    X = lambda p: ox + (p - pmin) / (pmax - pmin) * aw
    Y = lambda s: oy + (s - smin) / (smax - smin) * ah
    psi = np.linspace(smin, smax, 120)
    lo, hi = p_of(psi, F0 - HALF), p_of(psi, F0 + HALF)
    ax.add_patch(Polygon(np.c_[np.r_[X(lo), X(hi[::-1])], np.r_[Y(psi), Y(psi[::-1])]], closed=True,
                         fc=LSOM, ec=SOM, lw=1.0, zorder=1))
    for p in np.arange(0.12, 1.0, 0.06):
        for s in np.arange(1.2, 5.0, 0.25):
            inside = p_of(s, F0 - HALF) <= p <= p_of(s, F0 + HALF)
            ax.plot(X(p), Y(s), marker='o', ms=2.6 if inside else 2.0, mew=0,
                    color=SOM if inside else '#D9D9D9', zorder=2)
    ax.annotate('', xy=(ox + aw + 0.05, oy), xytext=(ox, oy), arrowprops=dict(arrowstyle='-|>', color=TXT, lw=1.0))
    ax.annotate('', xy=(ox, oy + ah + 0.05), xytext=(ox, oy), arrowprops=dict(arrowstyle='-|>', color=TXT, lw=1.0))
    ax.text(ox + aw / 2, oy - 0.07, 'Purity $p$', ha='center', va='top', fontsize=fs, color=TXT)
    ax.text(ox - 0.08, oy + ah / 2, r'Ploidy $\psi$', ha='right', va='center', rotation=90, fontsize=fs, color=TXT)
    xb, yb = X(p_of(psi_best, F0)), Y(psi_best)
    ax.plot(xb, yb, marker='*', ms=15, color=SOM, mec='white', mew=0.7, zorder=7)
    ax.text(xb + 0.13, yb, 'best fit', fontsize=11, color=SOM, va='center')
    ax.text(X(p_of(smax, F0)), oy + ah + 0.08, r'$f_0 \pm 0.05$', ha='center', va='bottom', fontsize=11.5,
            color=SOM, fontweight='bold')
    return X, Y


def draft():
    fig, ax = canvas()
    # inputs and what each changes
    ax.text(0.45, 3.0, 'LOH map (b)', fontsize=11.5, color=TXT, va='center', fontweight='bold')
    loh_icon(ax, 0.45, 1.3, 2.6)
    badge(ax, 1.45, 2.72, 1)
    ax.text(1.58, 2.72, 'BAF = 1 in\nLOH segments', fontsize=10.5, color=TXT, va='center', linespacing=0.95)
    ax.text(0.45, 2.3, 'Phase blocks (c)', fontsize=11.5, color=TXT, va='center', fontweight='bold')
    phase_icon(ax, 0.45, 1.3, 1.9)
    badge(ax, 1.45, 2.02, 2)
    ax.text(1.58, 2.02, 'Haplotype\nsegment BAF', fontsize=10.5, color=TXT, va='center', linespacing=0.95)
    # merge into f0
    ax.plot([2.42, 2.48, 2.48, 2.42], [2.82, 2.82, 1.92, 1.92], color='#A6A6A6', lw=1.2)
    ax.plot([2.48, 2.48], [2.37, 1.92], color='#A6A6A6', lw=1.2)
    arr(ax, 2.48, 1.92, 2.48, 1.62, c='#A6A6A6', cs='arc3,rad=0')
    rbox(ax, 0.45, 1.05, 2.12, 0.55, 'white', SOM, lw=1.1, r=0.06)
    badge(ax, 0.6, 1.47, 3)
    ax.text(0.74, 1.47, '$f_0$ from LOH segments', fontsize=11, color=TXT, va='center')
    ax.text(1.51, 1.2, r'$f_r = 1 - 2R_r\,(1 - B_r)$', fontsize=10.5, color=MUTE, ha='center', va='center')
    arr(ax, 2.59, 1.25, 2.8, 1.25, c=SOM, lw=1.4)
    # bounded search
    ax.text(3.45, 3.07, 'Bounded search', fontsize=11.5, color=TXT, ha='center', va='center', fontweight='bold')
    bounded_grid(ax, 2.85, 0.95, 1.35, 1.7)
    # outputs
    chips(ax, 0.45, 0.1, 1.24, 0.44, 0.08, fs=11)
    ax.text(0.45, 0.68, '$f$ > 0.9: refine somatic phasing (c)', fontsize=10, color=SOM, style='italic',
            va='center')
    return save(fig, 'fig1d_confirmed.png')


if __name__ == '__main__':
    p = draft()
    print(in_context(p, sys.argv[1], os.path.join(HERE, 'fig1d_confirmed_context.png')))
