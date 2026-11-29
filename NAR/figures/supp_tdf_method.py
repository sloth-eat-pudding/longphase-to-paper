"""Supplementary Figure: phasing-informed changes to the tumor-only copy-number fit (Methods, methods-tdf).

Layout chosen by the author (2026-11-29): 2 x 2 panels, one per Methods subsection (replaces the
earlier before/after rows).
Schematic data only. Writes supp_tdf_method.pdf (used by ../supplementary.tex) and a PNG preview in drafts/.
"""
import os
import sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'drafts'))
from fig1d_options import (plt, mini_restore, mini_folding, mini_landscape, clean, INK, AXIS, GRAY, ORANGE, BLUE)

plt.rcParams.update({'font.size': 7, 'axes.labelsize': 6.5, 'xtick.labelsize': 6, 'ytick.labelsize': 6})
TITLES = ['Restore BAF in LOH segments', 'Segment BAF from phased variants',
          'DNA fraction range from LOH segments', 'Ploidy scale correction']
NOTES = ['Set the segment BAF to 1.0 when LOH covers $\\geq\\lambda$ of the segment\nand AMBER keeps fewer than 30% of the expected sites',
         'Pool reads by haplotype in 100-kb cells within phase blocks\nto estimate an unfolded segment BAF $B$',
         'Calculate $f_r$ for each segment and search within $f_0 \\pm 0.05$,\nthe rightmost peak, which LOH segments form',
         'Refit near $2\\psi$ when the copy numbers fit a lattice at $2\\psi$\nand $\\psi \\geq 2$, within the $f_0$ range']


def lattice_rows(ax, rows):
    """Segment major/minor copy numbers under the psi fit (half-integer) and the 2psi fit (integer)."""
    rng = np.random.default_rng(3)
    base = np.array([0.5, 1.0, 1.0, 1.5, 1.5, 2.0, 2.5, 0.5, 1.5])
    jit = rng.normal(0, 0.04, base.size)
    for k in range(6):
        ax.axvline(k, color='#E6E6E6', lw=0.6, zorder=0)
    if 'psi' in rows:
        ax.scatter(base + jit, np.full(base.size, 1.0), s=9, color=GRAY, lw=0, zorder=3)
        ax.text(-0.35, 1.0, r'$\psi$', ha='right', va='center', fontsize=6.5, color=AXIS)
        ax.text(5.6, 1.0, 'off-integer', ha='right', va='bottom', fontsize=5.8, color=AXIS,
                transform=ax.transData)
    if '2psi' in rows:
        ax.scatter(2 * base + jit, np.full(base.size, 0.0), s=9, color=ORANGE, lw=0, zorder=3)
        ax.text(-0.35, 0.0, r'$2\psi$', ha='right', va='center', fontsize=6.5, color=ORANGE)
        ax.text(5.6, 0.12, 'integer', ha='right', va='bottom', fontsize=5.8, color=ORANGE, fontweight='bold')
    ax.set_xlim(-0.6, 5.6)
    ax.set_ylim(-0.6, 1.6)
    ax.set_xticks(range(6))
    ax.set_xlabel('Segment major/minor copy number', labelpad=1)
    clean(ax, left=False)


def main():
    """Layout chosen by the author (2026-11-29): 2 x 2 panels, one per Methods subsection."""
    from fig1d_options import mini_window, mini_lattice
    fig = plt.figure(figsize=(7.1, 4.9))
    cells = [(0.06, 0.56), (0.56, 0.56), (0.06, 0.08), (0.56, 0.08)]
    for i, (x, y) in enumerate(cells):
        fig.text(x - 0.04, y + 0.41, 'abcd'[i], fontsize=9, fontweight='bold', color=INK, va='top')
        fig.text(x, y + 0.405, TITLES[i], fontsize=7.5, fontweight='bold', color=INK, va='top')
        fig.text(x, y + 0.37, NOTES[i], fontsize=6.3, color=AXIS, va='top', linespacing=1.2)
        if i == 0:
            mini_restore(fig.add_axes([x + 0.03, y, 0.36, 0.26]))
        elif i == 1:
            mini_folding(fig.add_axes([x + 0.03, y, 0.36, 0.26]))
        elif i == 2:
            mini_window(fig.add_axes([x + 0.03, y, 0.36, 0.26]))
        else:
            mini_landscape(fig.add_axes([x + 0.02, y, 0.18, 0.26]))
            mini_lattice(fig.add_axes([x + 0.26, y + 0.02, 0.16, 0.2]))
    fig.savefig(os.path.join(HERE, 'supp_tdf_method.pdf'), bbox_inches='tight', facecolor='white')
    fig.savefig(os.path.join(HERE, 'drafts', 'supp_tdf_method_preview.png'), dpi=220, bbox_inches='tight',
                facecolor='white')


if __name__ == '__main__':
    main()
