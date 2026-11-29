"""Figure 1(d): balanced option A plus allele-specific copy number (ASCN).
  甲 (jia): inset of segment major/minor copy numbers on the integer lattice for the best fit
  乙 (yi):  ASCN shown as a genome track among the outputs
Illustrative only. Usage: python fig1d_ascn_options.py <Figure_1 300-dpi render>
"""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fig1d_small_options import canvas, rbox, arr, chips, save, in_context, plt, DARK, SOM, TXT, MUTE, LSOM, HERE
from fig1d_overview_options import grid
from fig1d_bounded_options import p_of, F0
from fig1d_balanced_options import badge, txt, icon_restore, icon_phase, icon_peak

MINOR = '#8FAADC'


def left_rows(ax, ys=(2.82, 2.12, 1.32)):
    rows = [(ys[0], 1, icon_restore, 'LOH (b)', 'BAF restored'),
            (ys[1], 2, icon_phase, 'Phasing (c)', 'haplotype BAF'),
            (ys[2], 3, icon_peak, 'Tumor DNA', 'fraction')]
    for y, n, icon, t1, t2 in rows:
        badge(ax, 0.5, y, n)
        icon(ax, 0.92, y - 0.22, 0.62, 0.44)
        txt(ax, 1.62, y + 0.09, t1, bold=True)
        txt(ax, 1.62, y - 0.12, t2, c=MUTE)
    ax.plot([2.6, 2.66, 2.66, 2.6], [ys[0], ys[0], ys[1], ys[1]], color='#A6A6A6', lw=1.1)
    arr(ax, 2.66, ys[1], 2.66, ys[2] + 0.3, c='#A6A6A6', cs='arc3,rad=0')


def lattice(ax, ox, oy, w, h, fs=10):
    """Segments of the best fit: major vs minor copy number fall on integers."""
    rng = np.random.default_rng(8)
    P = lambda v, L: (v + 0.45) / 3.6 * L
    for k in range(4):
        ax.plot([ox + P(k, w)] * 2, [oy, oy + h], color='#D9D9D9', lw=0.7, zorder=0)
        ax.plot([ox, ox + w], [oy + P(k, h)] * 2, color='#D9D9D9', lw=0.7, zorder=0)
    pts = [(0, 1), (1, 1), (0, 2), (1, 2), (1, 3), (0, 1), (1, 2), (2, 2)]
    for mi, ma in pts:
        ax.plot(ox + P(mi + rng.normal(0, 0.06), w), oy + P(ma + rng.normal(0, 0.06), h), 'o', ms=4.5,
                color=SOM, mec='white', mew=0.5, zorder=3)
    ax.plot([ox, ox + w], [oy, oy], color=TXT, lw=0.9)
    ax.plot([ox, ox], [oy, oy + h], color=TXT, lw=0.9)
    ax.text(ox + w / 2, oy - 0.05, 'Minor CN', ha='center', va='top', fontsize=fs, color=TXT)
    ax.text(ox - 0.05, oy + h / 2, 'Major CN', ha='right', va='center', rotation=90, fontsize=fs, color=TXT)


def ascn_track(ax, x0, y0, w, h, fs=10):
    """Major and minor copy number of each segment along the genome."""
    segs = [(0.0, 0.22, 2, 1), (0.22, 0.45, 3, 1), (0.45, 0.7, 2, 0), (0.7, 0.85, 1, 1), (0.85, 1.0, 2, 1)]
    Y = lambda c: y0 + c / 3.4 * h
    for a, b, ma, mi in segs:
        ax.plot([x0 + a * w, x0 + b * w], [Y(ma) + 0.012] * 2, color=DARK, lw=2.4, solid_capstyle='butt')
        ax.plot([x0 + a * w, x0 + b * w], [Y(mi) - 0.012] * 2, color=MINOR, lw=2.4, solid_capstyle='butt')
    ax.plot([x0, x0 + w], [y0, y0], color='#A6A6A6', lw=0.8)
    ax.text(x0 + w + 0.04, Y(2) + 0.04, 'major', fontsize=fs, color=DARK, va='center')
    ax.text(x0 + w + 0.04, Y(0.6), 'minor', fontsize=fs, color='#5B7FBF', va='center')


# ------------------------------------------------------------------ 甲: scoring inset under the search grid
def option_jia():
    fig, ax = canvas()
    left_rows(ax, ys=(2.82, 2.12, 1.42))
    arr(ax, 2.6, 1.42, 2.95, 1.9, c=SOM, lw=1.4, cs='arc3,rad=0.2')
    txt(ax, 3.6, 3.07, 'Bounded search', ha='center', bold=True)
    X, Y = grid(ax, 3.1, 1.8, 1.08, 1.1, fs=10.5, dots=(0.09, 0.4))
    sx, sy = X(p_of(2.9, F0)), Y(2.9)
    lattice(ax, 3.45, 0.5, 0.72, 0.72)
    arr(ax, sx + 0.12, sy, 4.12, 1.26, c=SOM, lw=1.1, ms=8, cs='arc3,rad=-0.45')
    txt(ax, 3.06, 1.38, 'integer\ncopy number', fs=9.5, c=SOM, ha='left')
    chips(ax, 0.45, 0.12, 0.8, 0.5, 0.08, fs=10.5, names=['Tumor DNA\nfraction', 'Ploidy', 'Allele-\nspecific CN'])
    txt(ax, 0.45, 0.82, 'high fraction: re-phase (c)', fs=10, c=SOM)
    return save(fig, 'fig1d_ascn_jia.png')


# ------------------------------------------------------------------ 乙: ASCN as an output track
def option_yi():
    fig, ax = canvas()
    left_rows(ax)
    arr(ax, 2.6, 1.32, 2.85, 1.32, c=SOM, lw=1.4)
    txt(ax, 3.55, 3.05, 'Bounded search', ha='center', bold=True)
    grid(ax, 3.05, 1.12, 1.12, 1.7, fs=11, dots=(0.09, 0.3))
    chips(ax, 0.45, 0.12, 0.95, 0.5, 0.08, fs=10.5, names=['Tumor DNA\nfraction', 'Ploidy', 'x'][:2])
    ascn_track(ax, 2.6, 0.14, 1.12, 0.5)
    txt(ax, 3.16, 0.79, 'Allele-specific CN', fs=10.5, ha='center', bold=True)
    txt(ax, 0.45, 0.82, 'high fraction: re-phase (c)', fs=10, c=SOM)
    return save(fig, 'fig1d_ascn_yi.png')


if __name__ == '__main__':
    base = sys.argv[1]
    for fn, tag in ((option_jia, 'jia'), (option_yi, 'yi')):
        print(in_context(fn(), base, os.path.join(HERE, f'fig1d_ascn_{tag}_context.png')))
