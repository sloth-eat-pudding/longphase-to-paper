"""Figure 1(d) drafts that show what LongPhase-TO changes in the tumor-only PURPLE fit.

Four changes (Supplementary Section app:tdf-implementation):
  1 restore BAF = 1.0 in LOH segments that AMBER emptied (LOH map)
  2 unfolded segment BAF from phase blocks (phased SNVs)
  3 DNA fraction window f0 +/- 0.05 from LOH segments (LOH map + phased BAF)
  4 2x ploidy scale correction from the integer copy-number lattice
Illustrative only. Usage: python fig1d_novelty_options.py <Figure_1 300-dpi render>
"""
import os
import sys
import numpy as np
from matplotlib.patches import Rectangle, FancyBboxPatch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fig1d_small_options import (canvas, rbox, arr, chips, blob, save, in_context, plt, W, H, HP1, HP2, DARK,
                                 SOM, TXT, MUTE, LSOM, HERE)

GRY = '#8C8C8C'


def badge(ax, x, y, n, c=SOM, fs=9.5, r=0.085):
    ax.add_patch(plt.Circle((x, y), r, fc=c, ec='none', zorder=8))
    ax.text(x, y - 0.005, str(n), ha='center', va='center', fontsize=fs, color='white', fontweight='bold',
            zorder=9)


def loh_icon(ax, x0, x1, y, h=0.09, gap=0.035):
    sp = x0 + 0.5 * (x1 - x0)
    rbox(ax, x0, y + h + gap, x1 - x0, h, HP1, '#9DC3E6', lw=0.7, r=h / 2)
    rbox(ax, x0, y, sp - x0, h, HP2, '#A9D18E', lw=0.7, r=h / 2)
    plt.rcParams['hatch.color'] = '#A9D18E'
    rbox(ax, sp, y, x1 - sp, h, 'white', '#A9D18E', lw=0.7, r=h / 2, hatch='//////')


def phase_icon(ax, x0, x1, y, h=0.09, gap=0.035):
    edges = np.linspace(x0, x1, 4)
    for a, b in zip(edges[:-1], edges[1:]):
        rbox(ax, a + 0.02, y + h + gap, b - a - 0.04, h, HP1, '#9DC3E6', lw=0.7, r=h / 2)
        rbox(ax, a + 0.02, y, b - a - 0.04, h, HP2, '#A9D18E', lw=0.7, r=h / 2)


def axes2d(ax, ox, oy, aw, ah, fs=12, xlabel='Tumor DNA fraction $f$', ylabel=r'Ploidy $\psi$'):
    ax.annotate('', xy=(ox + aw, oy), xytext=(ox, oy), arrowprops=dict(arrowstyle='-|>', color=TXT, lw=1.0))
    ax.annotate('', xy=(ox, oy + ah), xytext=(ox, oy), arrowprops=dict(arrowstyle='-|>', color=TXT, lw=1.0))
    ax.text(ox + aw / 2, oy - 0.07, xlabel, ha='center', va='top', fontsize=fs, color=TXT)
    ax.text(ox - 0.08, oy + ah / 2, ylabel, ha='right', va='center', rotation=90, fontsize=fs, color=TXT)


def gray_blob(ax, x, y, sx=0.17, sy=0.16):
    for a in np.linspace(1, 0.25, 6):
        ax.add_patch(plt.matplotlib.patches.Ellipse((x, y), 2 * sx * a, 2 * sy * a,
                                                    fc=plt.cm.Greys(0.15 + 0.45 * (1 - a)), ec='none',
                                                    zorder=2))


# ------------------------------------------------------------------ 2a: inputs on top feed the fit
def option_2a():
    fig, ax = canvas()
    # inputs from panels b and c
    ax.text(0.5, 3.0, 'LOH map (b)', fontsize=11.5, color=TXT, va='center', fontweight='bold')
    loh_icon(ax, 0.5, 1.75, 2.62)
    ax.text(2.05, 3.0, 'Phase blocks (c)', fontsize=11.5, color=TXT, va='center', fontweight='bold')
    phase_icon(ax, 2.05, 3.3, 2.62)
    # fit landscape
    ox, oy, aw, ah = 0.75, 0.5, 2.45, 1.6
    axes2d(ax, ox, oy, aw, ah)
    fx = ox + 1.95
    ax.add_patch(Rectangle((fx - 0.17, oy + 0.02), 0.34, ah - 0.1, fc=LSOM, ec='none', zorder=1))
    for xx in (fx - 0.17, fx + 0.17):
        ax.plot([xx, xx], [oy + 0.02, oy + ah - 0.08], color=SOM, lw=0.9, zorder=1)
    gray_blob(ax, ox + 0.85, oy + 0.45)
    blob(ax, fx, oy + 0.45, 0.9, sx=0.15, sy=0.15)
    blob(ax, fx, oy + 1.2, 0.85, sx=0.15, sy=0.15)
    ax.plot(ox + 0.85, oy + 0.45, marker='o', ms=7, mfc='white', mec=GRY, mew=1.6, zorder=5)
    ax.text(ox + 0.85, oy + 0.7, 'PURPLE', ha='center', fontsize=11, color=GRY)
    ax.plot(fx, oy + 0.45, marker='o', ms=6, mfc='white', mec=DARK, mew=1.4, zorder=5)
    ax.plot(fx, oy + 1.2, marker='*', ms=14, color=SOM, mec='white', mew=0.6, zorder=5)
    ax.text(fx + 0.2, oy + 0.45, r'$\psi$', fontsize=12.5, color=DARK, va='center')
    ax.text(fx + 0.2, oy + 1.05, r'$2\psi$', fontsize=12.5, color=SOM, va='center')
    arr(ax, fx - 0.2, oy + 0.5, fx - 0.2, oy + 1.13, c=SOM, lw=1.3, ms=9, cs='arc3,rad=-0.45')
    badge(ax, fx - 0.5, oy + 0.83, 4)
    # both inputs feed the LOH-derived window (restored and phased segment BAF)
    arr(ax, 1.12, 2.55, fx - 0.1, oy + ah - 0.04, c=SOM, lw=1.3, ms=9)
    badge(ax, 1.42, 2.47, 1)
    ax.text(1.55, 2.47, 'LOH BAF = 1', fontsize=10.5, color=SOM, va='center')
    arr(ax, 2.68, 2.55, fx + 0.03, oy + ah - 0.04, c=SOM, lw=1.3, ms=9)
    badge(ax, 2.83, 2.38, 2)
    ax.text(2.95, 2.38, 'phased\nBAF', fontsize=10, color=SOM, va='center', linespacing=0.9)
    badge(ax, fx + 0.3, oy + ah - 0.25, 3)
    ax.text(fx + 0.42, oy + ah - 0.25, '$f_0$', fontsize=13, color=SOM, fontweight='bold', va='center')
    # outputs
    chips(ax, 3.5, 2.38, 0.78, 0.5, 0.12, vertical=True, fs=10.5,
          names=['Tumor DNA\nfraction $f$', r'Ploidy $\psi$', 'Allele-\nspecific CN'])
    ax.text(3.89, 0.5, '$f$ > 0.9:\nre-phase (c)', fontsize=10, color=SOM, ha='center', va='center',
            style='italic', linespacing=0.95)
    return save(fig, 'fig1d_novelty_2a.png')


# ------------------------------------------------------------------ 2b: PURPLE (gray) vs LongPhase-TO (color)
def option_2b():
    fig, ax = canvas()
    aw, ah, oy = 1.4, 1.45, 1.0

    def panel(ox, title, sub, col):
        ax.text(ox + aw / 2, 2.95, title, ha='center', fontsize=12, color=col, fontweight='bold')
        ax.text(ox + aw / 2, 2.75, sub, ha='center', fontsize=10.5, color=col)
        axes2d(ax, ox, oy, aw, ah, fs=12, xlabel='$f$', ylabel='')
        ax.text(ox - 0.08, oy + ah / 2, r'$\psi$', ha='right', va='center', fontsize=12.5, color=TXT)

    # tumor-only PURPLE: high-f solutions weak, low-f solution chosen
    ox = 0.5
    panel(ox, 'Tumor-only PURPLE', 'folded BAF, LOH sites lost', GRY)
    gray_blob(ax, ox + 0.45, oy + 0.42, sx=0.21, sy=0.18)
    for yy in (0.42, 1.1):
        ax.add_patch(plt.matplotlib.patches.Ellipse((ox + 1.12, oy + yy), 0.2, 0.2, fc='#EDEDED', ec='none',
                                                    zorder=2))
    ax.plot(ox + 0.45, oy + 0.42, marker='*', ms=13, color=GRY, mec='white', mew=0.6, zorder=5)
    ax.text(ox + 0.45, oy + 0.7, 'low $f$', ha='center', fontsize=10.5, color=GRY)
    # arrow carrying the two new inputs
    arr(ax, 2.0, oy + 0.72, 2.42, oy + 0.72, c='#A6A6A6')
    badge(ax, 2.11, oy + 0.93, 1, r=0.075, fs=9)
    badge(ax, 2.31, oy + 0.93, 2, r=0.075, fs=9)
    # LongPhase-TO: high-f solutions supported, window and 2x check select one
    ox = 2.75
    panel(ox, 'LongPhase-TO', 'LOH map + phase blocks', SOM)
    fx = ox + 1.12
    ax.add_patch(Rectangle((fx - 0.14, oy + 0.02), 0.28, ah - 0.08, fc=LSOM, ec='none', zorder=1))
    for xx in (fx - 0.14, fx + 0.14):
        ax.plot([xx, xx], [oy + 0.02, oy + ah - 0.06], color=SOM, lw=0.9, zorder=1)
    badge(ax, fx, oy + ah + 0.04, 3, r=0.075, fs=9)
    gray_blob(ax, ox + 0.45, oy + 0.42, sx=0.15, sy=0.13)
    ax.plot(ox + 0.45, oy + 0.42, marker='x', ms=8, mew=1.8, color=GRY, zorder=5)
    blob(ax, fx, oy + 0.42, 0.9, sx=0.13, sy=0.13)
    blob(ax, fx, oy + 1.1, 0.85, sx=0.13, sy=0.13)
    ax.plot(fx, oy + 0.42, marker='o', ms=6, mfc='white', mec=DARK, mew=1.4, zorder=5)
    ax.plot(fx, oy + 1.1, marker='*', ms=13, color=SOM, mec='white', mew=0.6, zorder=5)
    arr(ax, fx - 0.17, oy + 0.47, fx - 0.17, oy + 1.04, c=SOM, lw=1.2, ms=8, cs='arc3,rad=-0.5')
    badge(ax, fx - 0.37, oy + 0.76, 4, r=0.075, fs=9)
    # key to the four changes
    items = [(1, 'BAF = 1 in LOH'), (2, 'Unfolded phased BAF'),
             (3, '$f_0$ window from LOH'), (4, r'2$\times$ ploidy check')]
    for k, (n, t) in enumerate(items):
        xx = 0.45 + (k % 2) * 1.95
        yy = 0.45 - (k // 2) * 0.27
        badge(ax, xx, yy, n, r=0.075, fs=9)
        ax.text(xx + 0.12, yy, t, fontsize=11, color=TXT, va='center')
    return save(fig, 'fig1d_novelty_2b.png')


if __name__ == '__main__':
    base = sys.argv[1]
    for fn, tag in ((option_2a, '2a'), (option_2b, '2b')):
        p = fn()
        print(in_context(p, base, os.path.join(HERE, f'fig1d_novelty_{tag}_context.png')))
