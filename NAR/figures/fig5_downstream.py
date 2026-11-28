"""Figure 5: biallelic tumor suppressor inactivation (a) and timing of somatic SNVs in gained LOH (b).

Reads supplementary.tex:
  (a) tab:canonical-tsg      one row per gene x cell line, calls per platform ("called/total")
  (b) tab:downstream-summary early and late SNV counts per dataset
Writes NAR/Figure_5.pdf and figures/drafts/Figure_5_final.png.
"""
import os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, '..', 'supplementary.tex')).read()


def table_rows(label):
    i = src.index('\\label{%s}' % label)
    j = src.index('\\end{tabular}', i)
    body = src[i:j].split('\\midrule', 1)[1]
    rows = []
    for l in body.splitlines():
        l = l.strip()
        if '&' in l and not l.startswith('%'):
            rows.append([c.strip() for c in l.rstrip('\\').strip().rstrip('\\').split('&')])
    return rows


NAVY, RED, EMPTY = '#3B4992', '#EE0000', '#F2F1ED'
INK2 = '#52514e'
plt.rcParams.update({
    'font.family': 'Arial', 'font.size': 7, 'axes.linewidth': 0.6,
    'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
})

# ---------- (a) data ----------
CELLS = ['COLO829', 'H1437', 'H2009', 'HCC1395', 'HCC1937', 'HCC1954', 'HG008']
GENES, EV = [], {}
for gene, cell, cls, hit, origin, ont, pb in table_rows('tab:canonical-tsg'):
    if gene not in GENES:
        GENES.append(gene)
    EV[(gene, cell)] = (cls, hit, ont, pb)


def short(cls, hit):
    if cls == 'HOMDEL':
        return ''
    hit = hit.replace('p.', '')
    if ' and ' in hit:
        return '2 hits'
    if hit.startswith('splice'):
        return 'splice'
    if 'deletion' in hit:
        return 'del'
    return hit


def fill(col, frac):
    """frac = 'k/n'. all runs -> full colour, some -> pale, none -> empty, no data -> None."""
    if frac in ('--', ''):
        return None
    k, n = map(int, frac.split('/'))
    return col if k == n else (col + '59' if k > 0 else EMPTY)


fig = plt.figure(figsize=(7.1, 2.75))
gs = fig.add_gridspec(1, 2, width_ratios=[1.2, 1], wspace=0.42)
ax = fig.add_subplot(gs[0])
w, h = 0.9, 0.84
for r, g in enumerate(GENES):
    for c, cl in enumerate(CELLS):
        x0, y0 = c - w / 2, r - h / 2
        e = EV.get((g, cl))
        if not e:
            ax.add_patch(Rectangle((x0, y0), w, h, fc=EMPTY, ec='white', lw=0.8))
            continue
        cls, hit, ont, pb = e
        col = NAVY if cls.startswith('Hit') else RED
        fo, fp = fill(col, ont), fill(col, pb)
        if fp is None:  # nanopore only (HG008): one undivided cell
            ax.add_patch(Rectangle((x0, y0), w, h, fc=fo, ec='white', lw=0.8))
        else:
            ax.add_patch(Rectangle((x0, y0), w / 2, h, fc=fo, ec='white', lw=0.8))
            ax.add_patch(Rectangle((x0 + w / 2, y0), w / 2, h, fc=fp, ec='white', lw=0.8))
        lab = short(cls, hit)
        if lab:
            full = fo == col and fp in (None, col)
            ax.text(c, r, lab, ha='center', va='center', fontsize=5.2 if len(lab) <= 6 else 4.6, fontweight='bold',
                    color='white' if full else col,
                    path_effects=[matplotlib.patheffects.withStroke(linewidth=1.6, foreground=col if full else 'white')])
ax.set_xlim(-0.55, len(CELLS) - 0.45)
ax.set_ylim(len(GENES) - 0.5, -0.5)
ax.set_xticks(range(len(CELLS)))
ax.set_xticklabels(CELLS, rotation=35, ha='right', fontsize=6.3)
ax.set_yticks(range(len(GENES)))
ax.set_yticklabels(GENES, fontstyle='italic', fontsize=6.5)
for s in ('left', 'bottom'):
    ax.spines[s].set_visible(False)
ax.tick_params(length=0)
ax.legend(handles=[Patch(fc=NAVY, label='Hit + LOH'), Patch(fc=RED, label='Homozygous deletion'),
                   Patch(fc=NAVY + '59', label='Not in every dataset'), Patch(fc=EMPTY, label='Not called')],
          ncol=4, fontsize=5.6, loc='lower left', bbox_to_anchor=(-0.03, 1.0), handlelength=1,
          columnspacing=0.8, handletextpad=0.4)
ax.text(1.0, -0.2, 'Left half, nanopore; right half, PacBio HiFi; HG008, nanopore only',
        transform=ax.transAxes, fontsize=5.4, ha='right', va='top', color=INK2)
ax.text(-0.2, 1.12, 'a', transform=ax.transAxes, fontweight='bold', fontsize=9)

# ---------- (b) timing ----------
timing = {}
for row in table_rows('tab:downstream-summary'):
    ds = row[0].replace('\\_', '_')
    if ds.startswith('Total') or ds.startswith('HG008'):
        continue
    e, l = int(row[4].replace(',', '')), int(row[5].replace(',', ''))
    cell = ds.split('_')[0]
    timing.setdefault(cell, []).append((row[1], 100.0 * e / (e + l), e + l))
names = list(timing)
ax = fig.add_subplot(gs[1])
for i, cl in enumerate(names):
    ps = [p for _, p, _ in timing[cl]]
    ax.plot([min(ps), max(ps)], [i, i], color='#cccccc', lw=3, solid_capstyle='round', zorder=1)
    for plat, p, n in timing[cl]:
        ont = plat == 'ONT'
        ax.scatter(p, i, marker='o' if ont else 's', s=20, fc=NAVY if ont else 'white', ec=NAVY, lw=0.9, zorder=3)
    ns = [n for _, _, n in timing[cl]]
    lab = f'{min(ns):,}' if min(ns) == max(ns) else f'{min(ns):,}–{max(ns):,}'
    ax.text(1.02, i, lab, va='center', fontsize=5.5, color=INK2, transform=ax.get_yaxis_transform())
ax.text(1.02, -0.85, 'Timed SNVs\nper dataset', fontsize=5.3, color=INK2, va='bottom',
        transform=ax.get_yaxis_transform())
ax.axvline(50, color='#bbbbbb', lw=0.6, ls='--', zorder=0)
ax.set_yticks(range(len(names)))
ax.set_yticklabels(names, fontsize=6.5)
ax.set_ylim(len(names) - 0.5, -0.5)
ax.set_xlim(0, 100)
ax.set_xlabel('Early SNVs among timed SNVs in gained LOH (%)')
ax.legend(handles=[Line2D([], [], marker='o', ls='', mfc=NAVY, mec=NAVY, label='Nanopore'),
                   Line2D([], [], marker='s', ls='', mfc='white', mec=NAVY, label='PacBio HiFi')],
          fontsize=6, loc='lower left', bbox_to_anchor=(0, 1.0), ncol=2, handletextpad=0.2)
ax.text(-0.3, 1.12, 'b', transform=ax.transAxes, fontweight='bold', fontsize=9)

out_pdf = os.path.join(HERE, '..', 'Figure_5.pdf')
out_png = os.path.join(HERE, 'drafts', 'Figure_5_final.png')
fig.savefig(out_pdf, bbox_inches='tight', facecolor='white')
fig.savefig(out_png, bbox_inches='tight', facecolor='white', dpi=250)
print('Saved', out_pdf)
