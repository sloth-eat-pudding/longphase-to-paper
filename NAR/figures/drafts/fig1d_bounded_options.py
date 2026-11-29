"""Figure 1(d) drafts built on the original panel: the LOH-inferred DNA fraction f0 bounds the
purity x ploidy search space. Figure 1 style (Calibri, haplotype colors). Illustrative only.
Usage: python fig1d_bounded_options.py <Figure_1 300-dpi render>
"""
import os
import sys
import numpy as np
from matplotlib.patches import Polygon, Rectangle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fig1d_small_options import (canvas, rbox, arr, chips, save, in_context, plt, HP1, HP2, DARK, BLUE, SOM, TXT,
                                 MUTE, LSOM, HERE, chrom)

F0, HALF = 0.78, 0.05
PSI_TRUE = 3.9


def p_of(psi, f):
    """Purity that gives DNA fraction f at ploidy psi: f = p psi / (p psi + 2 (1 - p))."""
    return 2 * f / (psi * (1 - f) + 2 * f)


def badge(ax, x, y, n, fs=10, r=0.09):
    ax.add_patch(plt.Circle((x, y), r, fc=DARK, ec='none', zorder=8))
    ax.text(x, y - 0.005, str(n), ha='center', va='center', fontsize=fs, color='white', fontweight='bold', zorder=9)


def kde(x, w, g, bw):
    d = sum(wi * np.exp(-0.5 * ((g - xi) / bw) ** 2) for xi, wi in zip(x, w))
    return d / d.max()


def hist_f0(ax, x0, y0, w, h, fs=11.5):
    """Implied DNA fraction of segments; the rightmost peak (LOH segments) gives f0."""
    rng = np.random.default_rng(4)
    g = np.linspace(0, 1, 300)
    fr = np.r_[rng.normal(0.36, 0.08, 40), rng.normal(F0, 0.018, 14)]
    wt = np.r_[np.full(40, 0.55), np.full(14, 1.7)]
    d = kde(fr, wt, g, 0.035)
    X, Y = x0 + g * w, y0 + d * h * 0.82
    lo, hi = x0 + (F0 - HALF) * w, x0 + (F0 + HALF) * w
    ax.add_patch(Rectangle((lo, y0), hi - lo, h, fc=LSOM, ec='none', zorder=1))
    ax.fill_between(X, y0, Y, color=HP1, lw=0, zorder=2)
    ax.plot(X, Y, color=BLUE, lw=1.4, zorder=3)
    ax.plot([x0, x0 + w], [y0, y0], color=TXT, lw=0.9, zorder=3)
    ax.plot([x0 + F0 * w] * 2, [y0, y0 + h], color=SOM, lw=1.2, ls=(0, (3, 2)), zorder=4)
    ax.text(x0 + F0 * w, y0 + h + 0.03, r'$f_0 \pm 0.05$', ha='center', va='bottom', fontsize=fs, color=SOM,
            fontweight='bold')
    ax.text(x0 + F0 * w - 0.12, y0 + 0.5 * h, 'LOH', ha='right', va='center', fontsize=fs - 1, color=SOM)
    ax.text(x0 + w / 2, y0 - 0.06, '$f_r$ of segments', ha='center', va='top', fontsize=fs - 0.5, color=TXT)
    for v, t in ((0, '0'), (1, '1')):
        ax.text(x0 + v * w, y0 - 0.06, t, ha='center', va='top', fontsize=fs - 1.5, color=MUTE)


def grid_fit(ax, ox, oy, aw, ah, fs=12, lattice=True):
    """Purity x ploidy grid; the f0 window is a curved band; only grid points inside it are searched."""
    pmin, pmax, smin, smax = 0.1, 1.0, 1.0, 5.0
    X = lambda p: ox + (p - pmin) / (pmax - pmin) * aw
    Y = lambda s: oy + (s - smin) / (smax - smin) * ah
    psi = np.linspace(smin, smax, 120)
    lo, hi = p_of(psi, F0 - HALF), p_of(psi, F0 + HALF)
    band = np.c_[np.r_[X(lo), X(hi[::-1])], np.r_[Y(psi), Y(psi[::-1])]]
    ax.add_patch(Polygon(band, closed=True, fc=LSOM, ec=SOM, lw=1.0, zorder=1))
    # grid points: faded outside the band, colored inside
    for p in np.arange(0.12, 1.0, 0.06):
        for s in np.arange(1.2, 5.0, 0.25):
            inside = p_of(s, F0 - HALF) <= p <= p_of(s, F0 + HALF)
            ax.plot(X(p), Y(s), marker='o', ms=2.6 if inside else 2.0, mew=0,
                    color=SOM if inside else '#D9D9D9', zorder=2)
    ax.annotate('', xy=(ox + aw + 0.05, oy), xytext=(ox, oy), arrowprops=dict(arrowstyle='-|>', color=TXT, lw=1.0))
    ax.annotate('', xy=(ox, oy + ah + 0.05), xytext=(ox, oy), arrowprops=dict(arrowstyle='-|>', color=TXT, lw=1.0))
    ax.text(ox + aw / 2, oy - 0.07, 'Purity $p$', ha='center', va='top', fontsize=fs, color=TXT)
    ax.text(ox - 0.08, oy + ah / 2, r'Ploidy $\psi$', ha='right', va='center', rotation=90, fontsize=fs, color=TXT)
    # candidate at psi (event penalty) and refit at 2 psi, both on the band
    s1, s2 = PSI_TRUE / 2, PSI_TRUE
    x1, y1, x2, y2 = X(p_of(s1, F0)), Y(s1), X(p_of(s2, F0)), Y(s2)
    if lattice:
        ax.plot(x1, y1, marker='o', ms=8, mfc='white', mec=DARK, mew=1.6, zorder=5)
        ax.text(x1 + 0.13, y1, r'$\psi$', fontsize=12.5, color=DARK, va='center')
        arr(ax, x1 - 0.1, y1 + 0.08, x2 - 0.1, y2 - 0.06, c=DARK, lw=1.3, ms=9, cs='arc3,rad=-0.35', z=6)
        ax.text(x1 - 0.55, (y1 + y2) / 2, r'2$\times$' + '\nlattice', fontsize=10.5, color=DARK, ha='center',
                va='center', linespacing=0.9)
    ax.plot(x2, y2, marker='*', ms=15, color=SOM, mec='white', mew=0.7, zorder=7)
    ax.text(x2 + 0.13, y2, r'$2\psi$' if lattice else 'best fit', fontsize=12.5, color=SOM, va='center')
    return X, Y


def phased_reads(ax, x0, x1, sp, ytop, rng, dy=0.068, hgt=0.045):
    """Reads split by haplotype: balanced outside LOH; in LOH only normal DNA carries HP2."""
    def stack(a, b, y, col, n):
        for i in range(n):
            u = a + rng.uniform(0, 0.12)
            v = b - rng.uniform(0, 0.12)
            ax.add_patch(Rectangle((u, y - i * dy), v - u, hgt, fc=col, ec='none', zorder=2))
        return y - n * dy
    y = stack(x0, sp - 0.05, ytop, HP1, 3)
    stack(x0, sp - 0.05, y - 0.02, HP2, 3)
    y = stack(sp + 0.05, x1, ytop, HP1, 5)
    yl = stack(sp + 0.05, x1, y - 0.02, HP2, 1)
    return yl


# ------------------------------------------------------------------ A: phased reads -> f0 -> bounded grid
def option_a():
    rng = np.random.default_rng(2)
    fig, ax = canvas()
    badge(ax, 0.55, 3.0, 1)
    ax.text(0.7, 3.0, 'Phased reads', fontsize=11.5, color=TXT, va='center')
    x0, x1, sp = 0.45, 2.2, 1.22
    chrom(ax, x0, x1, sp, 2.36, h=0.09, gap=0.03, fs=11)
    yl = phased_reads(ax, x0 + 0.02, x1 - 0.02, sp, 2.2, rng)
    ax.text((sp + x1) / 2, yl - 0.02, 'HP2 = normal DNA', ha='center', va='top', fontsize=10.5, color=MUTE)
    ax.text(x0, 1.37, r'$f_r = 1 - 2R_r(1 - B_r)$', fontsize=11.5, color=TXT, va='center')
    ax.text(x0, 1.12, r'peak over LOH $\rightarrow f_0$', fontsize=11, color=SOM, va='center')
    arr(ax, 2.05, 1.12, 3.8, 1.2, c=SOM, lw=1.3, ms=9, cs='arc3,rad=0.2')
    badge(ax, 2.6, 3.0, 2)
    ax.text(2.75, 3.0, 'Bounded search', fontsize=11.5, color=TXT, va='center')
    grid_fit(ax, 2.65, 1.0, 1.5, 1.8)
    chips(ax, 0.45, 0.1, 1.24, 0.44, 0.08, fs=11)
    ax.text(4.2, 0.62, '$f$ > 0.9: refine somatic phasing (c)', fontsize=10, color=SOM, style='italic',
            ha='right', va='bottom')
    return save(fig, 'fig1d_bounded_A.png')


# ------------------------------------------------------------------ B: restyle of the original three steps
def option_b():
    fig, ax = canvas()
    # 1 phased haplotype depth
    badge(ax, 0.55, 3.0, 1)
    ax.text(0.7, 3.0, 'Phased depth', fontsize=11.5, color=TXT, va='center')
    x0, x1, sp, y0 = 0.45, 2.05, 1.35, 2.0
    ax.add_patch(Rectangle((sp, y0 - 0.05), x1 - sp, 0.85, fc=LSOM, ec='none', zorder=0))
    ax.text((sp + x1) / 2, y0 + 0.72, 'LOH', ha='center', fontsize=11, color=SOM, fontweight='bold')
    for a, b, h1, h2 in ((x0, 0.9, 0.3, 0.3), (0.9, sp, 0.55, 0.3), (sp, x1, 0.55, 0.06)):
        ax.plot([a, b], [y0 + h1 + 0.02] * 2, color=BLUE, lw=2.6, solid_capstyle='butt')
        ax.plot([a, b], [y0 + h2 - 0.02] * 2, color='#70AD47', lw=2.6, solid_capstyle='butt')
    ax.text(x0 - 0.04, y0 + 0.33, 'HP1', fontsize=10, color=BLUE, ha='right', va='bottom')
    ax.text(x0 - 0.04, y0 + 0.27, 'HP2', fontsize=10, color='#5A8F38', ha='right', va='top')
    ax.text((sp + x1) / 2, y0 + 0.1, 'normal DNA', ha='center', va='bottom', fontsize=10, color=MUTE)
    arr(ax, 2.12, 2.35, 2.32, 2.35)
    # 2 f0 window
    badge(ax, 2.5, 3.0, 2)
    ax.text(2.65, 3.0, 'LOH DNA fraction', fontsize=11.5, color=TXT, va='center')
    hist_f0(ax, 2.5, 1.98, 1.65, 0.62, fs=11)
    # 3 bounded grid with 2x lattice
    badge(ax, 0.55, 1.45, 3)
    ax.text(0.7, 1.45, 'Bounded search', fontsize=11.5, color=TXT, va='center')
    grid_fit(ax, 0.95, 0.35, 1.7, 0.95, fs=11)
    arr(ax, 3.95, 1.76, 1.98, 1.34, c=SOM, lw=1.3, ms=9, cs='arc3,rad=0.1')
    chips(ax, 3.12, 1.32, 1.05, 0.34, 0.07, vertical=True, fs=10,
          names=['DNA fraction $f$', r'Ploidy $\psi$', 'Allele-specific CN'])
    ax.text(3.645, 0.08, '$f$ > 0.9: refine\nsomatic phasing (c)', fontsize=9.5, color=SOM, ha='center',
            va='bottom', style='italic', linespacing=0.9)
    return save(fig, 'fig1d_bounded_B.png')


if __name__ == '__main__':
    base = sys.argv[1]
    for fn, tag in ((option_a, 'A'), (option_b, 'B')):
        p = fn()
        print(in_context(p, base, os.path.join(HERE, f'fig1d_bounded_{tag}_context.png')))
