"""Three design drafts for Figure 1(d): phasing-informed fit of tumor DNA fraction and ploidy.

Illustrative (synthetic) data only. Writes fig1d_optionA.png, fig1d_optionB.png, fig1d_optionC.png
next to this script.
"""
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
INK, AXIS, GRAY, LGRAY = '#222222', '#555555', '#9A9A9A', '#E6E6E6'
BLUE, LBLUE = '#2E5A9C', '#DCE8F6'
ORANGE, LORANGE = '#C8641E', '#FBE3D0'
GREEN, LGREEN = '#4E8F3A', '#E2F0DA'
RED = '#C0392B'
HP1, HP2 = '#3B4992', '#EE0000'

plt.rcParams.update({'font.family': 'Arial', 'font.size': 6.5, 'axes.edgecolor': AXIS,
                     'axes.labelcolor': INK, 'xtick.color': AXIS, 'ytick.color': AXIS,
                     'axes.linewidth': 0.6, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
                     'xtick.major.size': 2, 'ytick.major.size': 2, 'xtick.labelsize': 5.5,
                     'ytick.labelsize': 5.5, 'axes.labelsize': 6, 'mathtext.fontset': 'custom',
                     'mathtext.rm': 'Arial', 'mathtext.it': 'Arial:italic'})
rng = np.random.default_rng(3)


# ---------------------------------------------------------------- helpers
def box(fig, x, y, w, h, fc, ec, lw=0.8, r=0.012, z=0):
    p = FancyBboxPatch((x, y), w, h, boxstyle=f'round,pad=0,rounding_size={r}', transform=fig.transFigure,
                       fc=fc, ec=ec, lw=lw, zorder=z)
    fig.add_artist(p)
    return p


def arrow(fig, x0, y0, x1, y1, c=GRAY, lw=1.0, ms=7, ls='-', cs='arc3'):
    a = FancyArrowPatch((x0, y0), (x1, y1), transform=fig.transFigure, arrowstyle='-|>', mutation_scale=ms,
                        color=c, lw=lw, linestyle=ls, connectionstyle=cs, zorder=5)
    fig.add_artist(a)


def badge(fig, x, y, n, c=ORANGE):
    fig.text(x, y, str(n), ha='center', va='center', fontsize=6, color='white', fontweight='bold',
             bbox=dict(boxstyle='circle,pad=0.18', fc=c, ec='none'), zorder=10)


def clean(ax, left=True, bottom=True):
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    ax.spines['left'].set_visible(left)
    ax.spines['bottom'].set_visible(bottom)
    if not left:
        ax.set_yticks([])
    if not bottom:
        ax.set_xticks([])


def kde(x, w, grid, bw):
    d = np.zeros_like(grid)
    for xi, wi in zip(x, w):
        d += wi * np.exp(-0.5 * ((grid - xi) / bw) ** 2)
    return d / d.max()


# ---------------------------------------------------------------- mini plots
def mini_restore(ax, before=True, after=True, show_legend=False):
    """Segment BAF track: LOH segment loses AMBER sites (x) and is restored to 1.0."""
    segs = [(0, 3, 0.5), (3, 6, 0.67), (6, 9.5, None), (9.5, 12, 0.5)]
    for a, b, v in segs:
        if v is None:
            ax.axvspan(a, b, color=LORANGE, lw=0, zorder=0)
            if before:
                xs = np.linspace(a + 0.3, b - 0.3, 7)
                ax.scatter(xs, np.full_like(xs, 0.95 + rng.normal(0, 0.01, xs.size)), marker='x', s=7,
                           color=GRAY, lw=0.6, zorder=2)
                ax.scatter(xs[1::3], 0.9 + rng.normal(0, 0.008, xs[1::3].size), s=4, color='#7FA7D9', zorder=2)
            if after:
                ax.plot([a, b], [1, 1], color=ORANGE, lw=2.2, solid_capstyle='butt', zorder=3)
            ax.text((a + b) / 2, 0.36, 'LOH', ha='center', fontsize=5.5, color=ORANGE, fontweight='bold')
        else:
            xs = np.linspace(a + 0.2, b - 0.2, 8)
            ax.scatter(xs, v + rng.normal(0, 0.03, xs.size), s=4, color='#7FA7D9', zorder=2, lw=0)
            ax.plot([a, b], [v, v], color=BLUE, lw=1.6, solid_capstyle='butt', zorder=3)
    ax.set_xlim(0, 12)
    ax.set_ylim(0.3, 1.1)
    ax.set_yticks([0.5, 1.0])
    ax.set_ylabel('Segment BAF', labelpad=1)
    clean(ax, bottom=False)


def mini_folding(ax, which='both'):
    """Balanced segment at low DNA fraction: folded per-site BAF is biased above 0.5;
    haplotype-pooled fraction h_c is centered on 0.5."""
    g = np.linspace(0.0, 1.0, 300)
    raw = rng.normal(0.5, 0.09, 4000)
    folded = np.where(raw < 0.5, 1 - raw, raw)
    if which in ('both', 'folded'):
        h, e = np.histogram(folded, bins=np.linspace(0.3, 1.0, 29), density=True)
        ax.bar(e[:-1], h / h.max(), width=e[1] - e[0], align='edge', color=LGRAY, ec='white', lw=0.3)
        med = np.median(folded)
        ax.axvline(med, color=GRAY, lw=0.9, ls='--')
        ax.text(med + 0.02, 1.02, f'folded\nmedian {med:.2f}', fontsize=5, color=AXIS, va='bottom')
    if which in ('both', 'phased'):
        hc = rng.normal(0.5, 0.035, 60)
        d = kde(hc, np.ones_like(hc), g, 0.025)
        ax.fill_between(g, d, color=LBLUE, lw=0)
        ax.plot(g, d, color=BLUE, lw=1.0)
        ax.axvline(0.5, color=BLUE, lw=0.9)
        if which == 'both':
            ax.text(0.43, 0.82, 'phased\n$h_c$', fontsize=5, color=BLUE, ha='right')
        else:
            ax.text(0.53, 1.02, 'phased $h_c$\nML $B$ = 0.50', fontsize=5, color=BLUE, va='bottom')
    ax.set_xlim(0.3, 1.0)
    ax.set_ylim(0, 1.35)
    ax.set_xticks([0.5, 0.75, 1.0])
    ax.set_xlabel('BAF of a balanced segment', labelpad=1)
    clean(ax, left=False)


def mini_window(ax, label=True):
    g = np.linspace(0, 1, 400)
    fr = np.r_[rng.normal(0.35, 0.08, 40), rng.normal(0.78, 0.02, 14)]
    w = np.r_[np.full(40, 0.6), np.full(14, 1.6)]
    d = kde(fr, w, g, 0.035)
    f0 = g[250:][np.argmax(d[250:])]
    ax.axvspan(f0 - 0.05, f0 + 0.05, color=LORANGE, lw=0)
    ax.fill_between(g, d, color=LBLUE, lw=0)
    ax.plot(g, d, color=BLUE, lw=1.0)
    ax.axvline(f0, color=ORANGE, lw=1.0, ls='--')
    if label:
        ax.text(f0 - 0.065, 1.1, r'$f_0 \pm 0.05$', ha='right', fontsize=5.8, color=ORANGE)
        ax.text(0.33, 0.78, 'non-LOH', fontsize=5, color=AXIS, ha='center')
        ax.text(f0 - 0.07, 0.55, 'LOH', fontsize=5, color=ORANGE, ha='right', fontweight='bold')
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.25)
    ax.set_xticks([0, 0.5, 1])
    ax.set_xlabel(r'Implied $f_r = 1 - 2R_r(1-B_r)$', labelpad=1)
    clean(ax, left=False)
    return f0


def landscape_grid(f0=0.78):
    f = np.linspace(0.1, 1.0, 220)
    psi = np.linspace(1.0, 5.0, 220)
    F, P = np.meshgrid(f, psi)
    z = (1.2 * np.exp(-(((F - 0.38) / 0.07) ** 2 + ((P - 2.0) / 0.35) ** 2))
         + 1.05 * np.exp(-(((F - f0) / 0.05) ** 2 + ((P - 2.0) / 0.3) ** 2))
         + 1.0 * np.exp(-(((F - f0) / 0.05) ** 2 + ((P - 4.0) / 0.35) ** 2)))
    return F, P, z


def mini_landscape(ax, f0=0.78, show_window=True, show_marks=True, compact=False):
    F, P, z = landscape_grid(f0)
    ax.contourf(F, P, z, levels=np.linspace(0.08, 1.25, 9), cmap='Blues', alpha=0.85)
    if show_window:
        ax.axvspan(f0 - 0.05, f0 + 0.05, color=ORANGE, alpha=0.18, lw=0)
        ax.axvline(f0 - 0.05, color=ORANGE, lw=0.6)
        ax.axvline(f0 + 0.05, color=ORANGE, lw=0.6)
    if show_marks:
        ax.scatter([0.38], [2.0], marker='x', s=16, color=GRAY, lw=1.0, zorder=4)
        ax.text(0.38, 2.55, 'outside\n$f_0$ range', ha='center', fontsize=4.8, color=AXIS)
        ax.scatter([f0], [2.0], marker='o', s=14, fc='white', ec=BLUE, lw=0.9, zorder=4)
        ax.scatter([f0], [4.0], marker='*', s=48, color=ORANGE, ec='white', lw=0.3, zorder=4)
        ax.text(f0 + 0.065, 2.0, r'$\psi$', fontsize=5.8, color=BLUE, va='center')
        ax.text(f0 + 0.065, 4.0, r'$2\psi$', fontsize=5.8, color=ORANGE, va='center')
    ax.set_xlim(0.1, 1.0)
    ax.set_ylim(1.0, 5.0)
    ax.set_xticks([0.2, 0.6, 1.0])
    ax.set_yticks([2, 4])
    ax.set_xlabel('Tumor DNA fraction $f$', labelpad=1)
    ax.set_ylabel(r'Ploidy $\psi$', labelpad=1)
    clean(ax)


def mini_lattice(ax, compact=False):
    """Major/minor copy numbers of segments under the psi fit and the 2psi fit."""
    base = np.array([0.5, 1.0, 1.0, 1.5, 1.5, 2.0, 2.5, 0.5, 1.5])
    jit = rng.normal(0, 0.04, base.size)
    for k in range(5):
        ax.axvline(k, color=LGRAY, lw=0.6, zorder=0)
    ax.scatter(base + jit, np.full(base.size, 1.0), s=9, color=GRAY, lw=0, zorder=3)
    ax.scatter(2 * base + jit, np.full(base.size, 0.0), s=9, color=ORANGE, lw=0, zorder=3)
    ax.text(-0.35, 1.0, r'$\psi$', ha='right', va='center', fontsize=6, color=AXIS)
    ax.text(-0.35, 0.0, r'$2\psi$', ha='right', va='center', fontsize=6, color=ORANGE)
    ax.text(5.35, 1.0, 'off-integer', va='center', fontsize=5, color=AXIS)
    ax.text(5.35, 0.0, 'integer', va='center', fontsize=5, color=ORANGE, fontweight='bold')
    ax.set_xlim(-0.6, 6.6)
    ax.set_ylim(-0.6, 1.6)
    ax.set_xticks(range(6))
    ax.spines['bottom'].set_bounds(-0.3, 5.3)
    ax.set_xlabel('Segment major/minor copy number', labelpad=1)
    clean(ax, left=False)


def mini_cells(ax):
    """LOH segment: tumor reads carry HP1 only, normal reads carry HP1 and HP2."""
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis('off')
    ax.text(2.4, 9.6, 'Tumor cells', ha='center', fontsize=5.8, color=INK, fontweight='bold')
    ax.text(7.6, 9.6, 'Normal cells', ha='center', fontsize=5.8, color=INK, fontweight='bold')
    for i in range(5):
        y = 8.2 - i * 1.15
        ax.plot([0.5, 4.3], [y, y], color=HP1, lw=2.2, solid_capstyle='round')
    for i in range(2):
        y = 8.2 - i * 2.3
        ax.plot([5.7, 9.5], [y, y], color=HP1, lw=2.2, solid_capstyle='round')
        ax.plot([5.7, 9.5], [y - 1.15, y - 1.15], color=HP2, lw=2.2, solid_capstyle='round')
    ax.plot([5.0, 5.0], [2.6, 9.0], color=LGRAY, lw=0.8)
    ax.text(2.4, 1.6, 'HP2 lost (LOH)', ha='center', fontsize=5.2, color=AXIS)
    ax.text(7.6, 1.6, 'HP2 reads only\nfrom normal DNA', ha='center', fontsize=5.2, color=HP2, va='center')


def output_strip(fig, x, y, w, h, loop_to=None):
    box(fig, x, y, w, h, '#FAFAFA', '#BBBBBB', lw=0.7)
    fig.text(x + 0.015, y + h * 0.62, r'$f = \dfrac{p\psi}{p\psi + 2(1-p)}$', fontsize=7.5, color=INK,
             va='center')
    fig.text(x + 0.015, y + h * 0.2, r'$p$: internal fit parameter', fontsize=5, color=AXIS, va='center')
    bx = x + w * 0.40
    bw = w * 0.17
    for i, (t, fc, ec) in enumerate([('Tumor DNA\nfraction $f$', LORANGE, ORANGE),
                                      (r'Ploidy $\psi$', LBLUE, BLUE),
                                      ('Allele-specific\ncopy number', LGREEN, GREEN)]):
        xx = bx + i * (bw + w * 0.02)
        box(fig, xx, y + h * 0.18, bw, h * 0.64, fc, ec, lw=0.8, r=0.008, z=2)
        fig.text(xx + bw / 2, y + h * 0.5, t, ha='center', va='center', fontsize=5.8, color=INK, zorder=3)
    if loop_to is not None:
        fig.text(loop_to[0], loop_to[1], loop_to[2], ha='center', va='center', fontsize=5.3, color=ORANGE,
                 style='italic')


def save(fig, name):
    p = os.path.join(HERE, name)
    fig.savefig(p, dpi=300)
    plt.close(fig)
    print(p)


W, H = 7.2, 5.6


# ---------------------------------------------------------------- Option A
def option_a():
    """PURPLE backbone in gray; the four phasing-informed modifications as numbered orange cards."""
    fig = plt.figure(figsize=(W, H))
    fig.text(0.02, 0.975, 'Option A  |  Backbone + four modifications', fontsize=8, fontweight='bold',
             va='top', color=INK)
    fig.text(0.02, 0.945, 'Gray = tumor-only AMBER/COBALT/PURPLE steps; orange = what the LOH map and phased '
             'variants change', fontsize=5.8, color=AXIS, va='top')
    # backbone
    steps = ['Read depth\n(COBALT)', 'Site BAF\n(AMBER)', 'Segmentation', 'Purity-ploidy\ngrid fit (PURPLE)',
             'Best fit']
    xs = np.linspace(0.02, 0.83, 5)
    bw = 0.15
    for i, (s, x) in enumerate(zip(steps, xs)):
        box(fig, x, 0.80, bw, 0.075, '#F2F2F2', GRAY)
        fig.text(x + bw / 2, 0.8375, s, ha='center', va='center', fontsize=6, color=INK)
        if i < 4:
            arrow(fig, x + bw + 0.003, 0.8375, xs[i + 1] - 0.003, 0.8375)
    # cards: (x, title, subtitle, plot, backbone step it modifies, input used)
    cards = [(0.02, 'Restore LOH BAF', 'AMBER drops LOH sites in a\nnearly pure tumor: set BAF = 1.0',
              mini_restore, 1, ('LOH map', LORANGE, ORANGE)),
             (0.265, 'Phased BAF', 'Pool reads by haplotype:\nno folding bias', mini_folding, 2,
              ('Phased variants', LBLUE, BLUE)),
             (0.51, 'LOH-derived range', 'Fit only within $f_0 \\pm 0.05$', mini_window, 3,
              ('LOH map', LORANGE, ORANGE)),
             (0.755, '2$\\times$ ploidy check', 'Refit at $2\\psi$ if copy numbers\nare closer to integers',
              mini_lattice, 4, None)]
    cw, ch, cy = 0.225, 0.53, 0.20
    for k, (x, title, sub, fn, step, tg) in enumerate(cards, 1):
        box(fig, x, cy, cw, ch, 'white', ORANGE, lw=0.9)
        badge(fig, x + 0.018, cy + ch - 0.025, k)
        fig.text(x + 0.035, cy + ch - 0.025, title, fontsize=6.3, fontweight='bold', color=INK, va='center')
        fig.text(x + 0.012, cy + ch - 0.055, sub, fontsize=5.3, color=AXIS, va='top')
        if tg:
            tag, tfc, tec = tg
            fig.text(x + cw - 0.01, cy + ch - 0.025, tag, fontsize=4.8, color=INK, ha='right', va='center',
                     bbox=dict(boxstyle='round,pad=0.25', fc=tfc, ec=tec, lw=0.5))
        ax = fig.add_axes([x + 0.045, cy + 0.07, cw - 0.06, ch * 0.58])
        fn(ax)
        tx = xs[step] + bw / 2
        arrow(fig, x + cw / 2, cy + ch + 0.003, tx, 0.798, c=ORANGE, lw=0.9, cs='arc3,rad=0')
    # output
    output_strip(fig, 0.02, 0.03, 0.96, 0.12)
    arrow(fig, 0.5, 0.197, 0.5, 0.153, c=GRAY)
    fig.text(0.885, 0.163, '$f > 0.9$: refine somatic phasing once (panel c)', fontsize=5.2, color=ORANGE,
             style='italic', ha='right')
    save(fig, 'fig1d_optionA.png')


# ---------------------------------------------------------------- Option B
def option_b():
    """Mechanism first: why LOH constrains f, then how the fit picks one solution."""
    fig = plt.figure(figsize=(W, H))
    fig.text(0.02, 0.975, 'Option B  |  Mechanism story: from LOH reads to one solution', fontsize=8,
             fontweight='bold', va='top', color=INK)
    fig.text(0.02, 0.945, 'Top row explains why LOH segments measure $f$; bottom row shows how the fit '
             'removes the two ambiguous solutions', fontsize=5.8, color=AXIS, va='top')

    def stage(x, y, w, h, n, title):
        box(fig, x, y, w, h, 'white', '#BBBBBB', lw=0.7)
        badge(fig, x + 0.018, y + h - 0.025, n, c=BLUE)
        fig.text(x + 0.036, y + h - 0.025, title, fontsize=6.4, fontweight='bold', color=INK, va='center')

    # 1 reads in LOH
    stage(0.02, 0.54, 0.30, 0.38, 1, 'In LOH, the lost haplotype = normal DNA')
    mini_cells(fig.add_axes([0.03, 0.57, 0.28, 0.30]))
    # 2 phased BAF and depth
    stage(0.345, 0.54, 0.30, 0.38, 2, 'Phased depth and BAF per segment')
    ax = fig.add_axes([0.40, 0.735, 0.235, 0.12])
    segs = [(0, 3, 1.0), (3, 6, 1.45), (6, 9.5, 0.62), (9.5, 12, 1.0)]
    for a, b, v in segs:
        xs = np.linspace(a + 0.2, b - 0.2, 7)
        ax.scatter(xs, v + rng.normal(0, 0.04, xs.size), s=4, color='#7FA7D9', lw=0)
        ax.plot([a, b], [v, v], color=BLUE, lw=1.6)
    ax.axvspan(6, 9.5, color=LORANGE, lw=0, zorder=0)
    ax.set_xlim(0, 12)
    ax.set_ylim(0.3, 1.8)
    ax.set_yticks([0.5, 1.0, 1.5])
    ax.set_ylabel('Depth $R$', labelpad=1)
    ax.text(7.75, 1.55, '$R_r$', ha='center', fontsize=5.8, color=ORANGE)
    clean(ax, bottom=False)
    ax = fig.add_axes([0.40, 0.575, 0.235, 0.13])
    mini_restore(ax, before=False, after=True)
    ax.text(7.75, 0.82, '$B_r$ (restored)', ha='center', fontsize=5.3, color=ORANGE)
    # 3 window
    stage(0.67, 0.54, 0.31, 0.38, 3, 'LOH segments give $f_0$')
    f0 = mini_window(fig.add_axes([0.70, 0.62, 0.26, 0.22]))
    arrow(fig, 0.322, 0.73, 0.343, 0.73)
    arrow(fig, 0.647, 0.73, 0.668, 0.73)
    # 4 landscape
    stage(0.02, 0.17, 0.47, 0.34, 4, 'Grid fit restricted to the LOH range')
    ax = fig.add_axes([0.08, 0.215, 0.24, 0.22])
    mini_landscape(ax, f0)
    fig.text(0.34, 0.40, 'Three local optima fit\nthe same depth and BAF:', fontsize=5.4, color=INK, va='top')
    fig.text(0.34, 0.345, '$\\times$  low $f$: removed by\n    the $f_0$ range', fontsize=5.3, color=AXIS,
             va='top')
    fig.text(0.34, 0.285, '$\\circ$  $\\psi$ vs $\\star$ $2\\psi$: same $f$,\n    tested in step 5',
             fontsize=5.3, color=AXIS, va='top')
    # 5 lattice
    stage(0.51, 0.17, 0.47, 0.34, 5, '2$\\times$ ploidy check on integer copy number')
    mini_lattice(fig.add_axes([0.58, 0.235, 0.30, 0.17]))
    fig.text(0.53, 0.43, 'Keep the ploidy scale whose segment copy numbers are closest to integers',
             fontsize=5.3, color=AXIS)
    arrow(fig, 0.492, 0.34, 0.508, 0.34)
    output_strip(fig, 0.02, 0.025, 0.96, 0.12)
    fig.text(0.885, 0.152, '$f > 0.9$: refine somatic phasing once (panel c)', fontsize=5.2, color=ORANGE,
             style='italic', ha='right')
    save(fig, 'fig1d_optionB.png')


# ---------------------------------------------------------------- Option C
def option_c():
    """Before/after rows: tumor-only PURPLE alone (gray) vs with LOH map and phasing (color)."""
    fig = plt.figure(figsize=(W, H))
    fig.text(0.02, 0.975, 'Option C  |  Before / after: three failure modes of tumor-only fitting',
             fontsize=8, fontweight='bold', va='top', color=INK)
    fig.text(0.02, 0.945, 'Same "gray before, color after" style as Figure 3', fontsize=5.8, color=AXIS,
             va='top')
    fig.text(0.37, 0.905, 'Tumor-only PURPLE', ha='center', fontsize=7, color=GRAY, fontweight='bold')
    fig.text(0.76, 0.905, '+ LOH map and phased variants', ha='center', fontsize=7, color=ORANGE,
             fontweight='bold')
    rows = [('Nearly pure tumor:\nLOH sites dropped', 0.66),
            ('Low DNA fraction:\nfolded BAF biased', 0.42),
            ('Several fits equally\ngood (low $f$, $\\psi$/$2\\psi$)', 0.18)]
    for k, (lab, y) in enumerate(rows, 1):
        badge(fig, 0.03, y + 0.17, k)
        fig.text(0.045, y + 0.17, lab, fontsize=6, color=INK, va='top', fontweight='bold')
        box(fig, 0.19, y, 0.37, 0.215, '#FAFAFA', LGRAY, lw=0.6)
        box(fig, 0.58, y, 0.40, 0.215, 'white', ORANGE, lw=0.8)
        arrow(fig, 0.562, y + 0.11, 0.578, y + 0.11, c=ORANGE)
    # row 1
    ax = fig.add_axes([0.24, 0.70, 0.30, 0.14])
    mini_restore(ax, before=True, after=False)
    ax.text(7.75, 0.62, 'few sites left', ha='center', fontsize=5, color=AXIS)
    ax = fig.add_axes([0.63, 0.70, 0.33, 0.14])
    mini_restore(ax, before=False, after=True)
    ax.text(7.75, 0.82, 'BAF = 1.0 if LOH\ncovers ≥80%', ha='center', fontsize=5, color=ORANGE, va='top')
    # row 2
    mini_folding(fig.add_axes([0.24, 0.47, 0.30, 0.12]), which='folded')
    mini_folding(fig.add_axes([0.63, 0.47, 0.33, 0.12]), which='phased')
    # row 3
    F, P, z = landscape_grid(0.78)
    ax = fig.add_axes([0.24, 0.225, 0.13, 0.14])
    mini_landscape(ax, 0.78, show_window=False, show_marks=False)
    ax.scatter([0.78], [1.95], marker='o', s=14, fc='white', ec=GRAY, lw=0.9, zorder=4)
    fig.text(0.40, 0.33, 'Event penalty picks $\\psi$:\nploidy halved or $f$\nunderestimated in\npure samples', fontsize=5.2, color=AXIS,
             va='top')
    ax = fig.add_axes([0.63, 0.225, 0.13, 0.14])
    mini_landscape(ax, 0.78)
    for t in ax.texts[:1]:
        t.set_visible(False)
    ax = fig.add_axes([0.80, 0.235, 0.15, 0.10])
    mini_lattice(ax)
    for t in ax.texts[2:]:
        t.set_visible(False)
    ax.set_xlabel('Copy number', labelpad=1)
    output_strip(fig, 0.02, 0.025, 0.96, 0.12)
    fig.text(0.885, 0.152, '$f > 0.9$: refine somatic phasing once (panel c)', fontsize=5.2, color=ORANGE,
             style='italic', ha='right')
    save(fig, 'fig1d_optionC.png')


if __name__ == '__main__':
    option_a()
    option_b()
    option_c()
