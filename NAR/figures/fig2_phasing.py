"""Figure 2(a,b): phasing accuracy on HG008 and block N50 on the cell lines.

Reads supplementary.tex: tab:hg008-phasing (switch error rate, phase-correct N50) and
tab:phasing-performance (block N50). Writes figures/fig2_phasing.png, which is placed in
Figure_2.pptx as the top row (panel letters a and b are text boxes in the pptx).
Style: "gray before, color after", as in Figure 3.
"""
import os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, '..', 'supplementary.tex')).read()


def table_rows(label):
    i = src.index('\\label{%s}' % label)
    j = src.index('\\end{tabular}', i)
    rows = []
    for l in src[i:j].splitlines():
        l = l.strip()
        if '&' not in l or l.startswith('%'):
            continue
        rows.append([c.strip() for c in l.rstrip('\\').split('&')])
    return rows


TOOLS = ['HapCUT2', 'WhatsHap', 'LongPhase', 'LongPhase-TO']

# HG008 accuracy
fracs, ser, pcn = [], {t: [] for t in TOOLS}, {t: [] for t in TOOLS}
for c in table_rows('tab:hg008-phasing'):
    if len(c) == 4 and re.match(r'^[0-9.]+$', c[0]) and c[1] in TOOLS:
        f = float(c[0])
        if f not in fracs:
            fracs.append(f)
        ser[c[1]].append(float(c[2]))
        pcn[c[1]].append(float(c[3]))

# Cell-line block N50
n50, datasets = {t: {} for t in TOOLS}, []
for c in table_rows('tab:phasing-performance'):
    if len(c) == 6 and c[1] in TOOLS and re.match(r'^[0-9]+$', c[4]):
        ds = c[0].replace('\\_', ' ')
        if ds not in datasets:
            datasets.append(ds)
        n50[c[1]][ds] = int(c[4]) / 1e6
assert len(datasets) == 8 and len(fracs) == 5, (datasets, fracs)

plt.rcParams.update({
    'font.family': 'Arial', 'font.size': 7, 'axes.linewidth': 0.6,
    'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
})
ST = {
    'HapCUT2': dict(c='#9a9a9a', m='^', ls='--', fc='white'),
    'WhatsHap': dict(c='#9a9a9a', m='s', ls=':', fc='white'),
    'LongPhase': dict(c='#555555', m='D', ls='-', fc='white'),
    'LongPhase-TO': dict(c='#EE0000', m='o', ls='-', fc='#EE0000'),
}

fig = plt.figure(figsize=(8.8, 2.0))
gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, 0.22, 1.3], wspace=0.5)
xt = [0.2, 0.4, 0.6, 0.8, 1.0]
for k, (vals, ylab) in enumerate([(ser, 'Switch error rate (%)'), (pcn, 'Phase-correct N50 (Mb)')]):
    ax = fig.add_subplot(gs[k])
    for t in TOOLS:
        s = ST[t]
        ax.plot(fracs, vals[t], color=s['c'], marker=s['m'], ls=s['ls'], mfc=s['fc'], mec=s['c'],
                ms=3.4, lw=1.4 if t == 'LongPhase-TO' else 0.9, label=t,
                zorder=4 if t == 'LongPhase-TO' else 2)
    ax.set_xticks(xt)
    ax.set_xticklabels([f'{x:.1f}' for x in xt])
    ax.set_xlim(0.13, 1.07)
    ax.set_ylim(0, None)
    ax.set_xlabel('Tumor DNA fraction')
    ax.set_ylabel(ylab)
    ax.set_title('HG008 (nanopore)', fontsize=7)
    if k == 0:
        ax.legend(fontsize=5.8, loc='upper left', handlelength=2.2, borderaxespad=0.1)

ax = fig.add_subplot(gs[3])
y = np.arange(len(datasets))[::-1]
for i, ds in enumerate(datasets):
    base = max(n50[t][ds] for t in TOOLS[:3])
    lo = min(n50[t][ds] for t in TOOLS[:3])
    to = n50['LongPhase-TO'][ds]
    ax.plot([lo, to], [y[i]] * 2, color='#dddddd', lw=2.2, zorder=1, solid_capstyle='round')
    ax.text(1.02, y[i], f'{to / base:.1f}×', va='center', ha='left', fontsize=6, color='#EE0000',
            transform=ax.get_yaxis_transform())
for t in TOOLS:
    s = ST[t]
    ax.scatter([n50[t][ds] for ds in datasets], y, marker=s['m'], s=15 if t == 'LongPhase-TO' else 12,
               facecolor=s['fc'], edgecolor=s['c'], lw=0.8, zorder=3)
ax.set_xscale('log')
ax.set_xlim(0.2, 45)
ax.set_xticks([0.3, 1, 3, 10, 30])
ax.set_xticklabels(['0.3', '1', '3', '10', '30'])
ax.set_yticks(y)
ax.set_yticklabels(datasets, fontsize=6.3)
ax.set_ylim(-0.6, len(datasets) - 0.4)
ax.set_xlabel('Block N50 (Mb)')
ax.set_title('Pure cell lines (nanopore)', fontsize=7)

out = os.path.join(HERE, 'fig2_phasing.png')
fig.savefig(out, dpi=600, bbox_inches='tight', facecolor='white')
print('Saved', out)
