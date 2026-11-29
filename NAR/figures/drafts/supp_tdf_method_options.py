"""Layout drafts for a Supplementary Figure on the phasing-informed copy-number fit (Methods, methods-tdf).
Panels follow the four Methods subsections: (a) restoring BAF in LOH segments, (b) segment BAF from phased
variants, (c) DNA fraction range from LOH segments, (d) ploidy scale correction. Schematic data only.
Writes supp_tdf_method_opt1.png ... opt3.png next to this script.
"""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fig1d_options as M          # sets Arial rcParams and provides the mini plots
from fig1d_options import (plt, mini_restore, mini_folding, mini_window, mini_landscape, mini_lattice, box, arrow,
                           INK, AXIS, GRAY, LGRAY, ORANGE, LORANGE, BLUE, LBLUE)

HERE = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({'font.size': 7, 'axes.labelsize': 6.5, 'xtick.labelsize': 6, 'ytick.labelsize': 6})
TITLES = ['Restore BAF in LOH segments', 'Segment BAF from phased variants',
          'DNA fraction range from LOH segments', 'Ploidy scale correction']
NOTES = ['LOH map covers $\\geq\\lambda$ of a segment and few sites\nremain: set BAF = 1.0',
         'Pool reads by haplotype in 100-kb cells;\nHMM over orientation gives unfolded $B$',
         '$f_r = 1 - 2R_r(1-B_r)$ per segment;\nrightmost peak gives $f_0$; search $f_0 \\pm 0.05$',
         'Copy numbers on a half-integer lattice:\nrefit near $2\\psi$ inside the $f_0$ range']
TITLES2 = ['Restore BAF\nin LOH segments', 'Segment BAF from\nphased variants', 'DNA fraction range\nfrom LOH segments',
           'Ploidy scale\ncorrection']
NOTES2 = ['LOH covers $\\geq\\lambda$ and few sites\nremain: set BAF = 1.0', 'Pool reads by haplotype;\nHMM gives unfolded $B$',
          'Rightmost peak of $f_r$\ngives $f_0$; search $f_0 \\pm 0.05$', 'Half-integer copy numbers:\nrefit near $2\\psi$']


def letter(fig, x, y, s):
    fig.text(x, y, s, fontsize=9, fontweight='bold', color=INK, va='top')


def save(fig, name):
    p = os.path.join(HERE, name)
    fig.savefig(p, dpi=220, facecolor='white', bbox_inches='tight')
    plt.close(fig)
    print(p)


def panel_axes(fig, rect):
    return fig.add_axes(rect)


# ------------------------------------------------------------------ option 1: 2 x 2 grid
def opt1():
    fig = plt.figure(figsize=(7.1, 4.9))
    cells = [(0.06, 0.56), (0.56, 0.56), (0.06, 0.08), (0.56, 0.08)]
    draw = [lambda a: mini_restore(a), lambda a: mini_folding(a), lambda a: mini_window(a),
            lambda a: (mini_landscape(a))]
    for i, ((x, y), fn) in enumerate(zip(cells, draw)):
        letter(fig, x - 0.04, y + 0.41, 'abcd'[i])
        fig.text(x, y + 0.405, TITLES[i], fontsize=7.5, fontweight='bold', color=INK, va='top')
        fig.text(x, y + 0.37, NOTES[i], fontsize=6.5, color=AXIS, va='top')
        if i == 3:
            mini_landscape(fig.add_axes([x + 0.02, y, 0.18, 0.26]))
            mini_lattice(fig.add_axes([x + 0.26, y + 0.02, 0.16, 0.2]))
        else:
            fn(fig.add_axes([x + 0.03, y, 0.36, 0.26]))
    save(fig, 'supp_tdf_method_opt1.png')


# ------------------------------------------------------------------ option 2: workflow strip + four panels
def opt2():
    fig = plt.figure(figsize=(7.1, 3.9))
    # workflow
    steps = ['BAM scan\n(shared with phasing)', 'Depth (COBALT)\nsite BAF (AMBER)', 'Segmentation',
             'Purity-ploidy\ngrid fit (PURPLE)', 'Tumor DNA fraction,\nploidy, allele-specific CN']
    xs = np.linspace(0.02, 0.81, 5)
    bw = 0.17
    for i, (s, x) in enumerate(zip(steps, xs)):
        last = i == 4
        box(fig, x, 0.82, bw, 0.12, LORANGE if last else '#F2F2F2', ORANGE if last else GRAY, lw=0.7)
        fig.text(x + bw / 2, 0.88, s, ha='center', va='center', fontsize=6.5, color=INK)
        if i < 4:
            arrow(fig, x + bw + 0.002, 0.88, xs[i + 1] - 0.002, 0.88)
    for k, (xa, lab) in enumerate([(xs[1] + bw * 0.7, 'a'), (xs[2] + bw * 0.5, 'b'), (xs[3] + bw * 0.3, 'c'),
                                   (xs[3] + bw * 0.8, 'd')]):
        fig.text(xa, 0.79, lab, ha='center', va='top', fontsize=6.5, color='white', fontweight='bold',
                 bbox=dict(boxstyle='circle,pad=0.2', fc=ORANGE, ec='none'))
    fig.text(0.02, 0.76, 'Orange: LongPhase-TO changes using the LOH map (a, c) and phased variants (b); '
             'gray: tumor-only AMBER/COBALT/PURPLE algorithms reimplemented in C++', fontsize=6, color=AXIS,
             va='top')
    arrow(fig, xs[4] + bw / 2, 0.945, xs[0] + bw / 2, 0.945, c=ORANGE, lw=0.8, cs='arc3,rad=0.12')
    fig.text(0.5, 1.08, '$f > 0.9$: refine somatic phasing once', ha='center', fontsize=6.3, color=ORANGE,
             style='italic')
    # four panels
    x0s = [0.02, 0.27, 0.52, 0.77]
    for i, x in enumerate(x0s):
        letter(fig, x, 0.66, 'abcd'[i])
        fig.text(x + 0.025, 0.66, TITLES2[i], fontsize=7, fontweight='bold', color=INK, va='top', linespacing=1.0)
        fig.text(x + 0.025, 0.575, NOTES2[i], fontsize=6, color=AXIS, va='top')
        ax = fig.add_axes([x + 0.04, 0.1, 0.19, 0.36])
        [mini_restore, mini_folding, mini_window, mini_landscape][i](ax)
    save(fig, 'supp_tdf_method_opt2.png')


# ------------------------------------------------------------------ option 3: before (gray) / after (color) rows
def opt3():
    fig = plt.figure(figsize=(7.1, 4.3))
    x0s = [0.1, 0.33, 0.56, 0.79]
    fig.text(0.0, 0.64, 'Tumor-only AMBER/COBALT/PURPLE', fontsize=6.5, color=GRAY, va='center', ha='left',
             fontweight='bold', rotation=90)
    fig.text(0.0, 0.22, 'LongPhase-TO', fontsize=6.5, color=ORANGE, va='center', ha='left', fontweight='bold',
             rotation=90)
    for i, x in enumerate(x0s):
        letter(fig, x - 0.03, 1.0, 'abcd'[i])
        fig.text(x, 0.995, TITLES2[i], fontsize=7, fontweight='bold', color=INK, va='top', linespacing=1.0)
        fig.text(x, 0.915, NOTES2[i], fontsize=6, color=AXIS, va='top')
        a1 = fig.add_axes([x + 0.03, 0.5, 0.17, 0.26])
        a2 = fig.add_axes([x + 0.03, 0.08, 0.17, 0.26])
        if i == 0:
            mini_restore(a1, before=True, after=False)
            mini_restore(a2, before=False, after=True)
        elif i == 1:
            mini_folding(a1, 'folded')
            mini_folding(a2, 'phased')
        elif i == 2:
            mini_landscape(a1, show_window=False, show_marks=False)
            mini_landscape(a2, show_window=True, show_marks=True)
        else:
            mini_landscape(a1, show_window=True, show_marks=False)
            a1.scatter([0.78], [1.95], marker='*', s=40, color=GRAY, zorder=5)
            mini_lattice(a2)
    save(fig, 'supp_tdf_method_opt3.png')


if __name__ == '__main__':
    opt1()
    opt2()
    opt3()
