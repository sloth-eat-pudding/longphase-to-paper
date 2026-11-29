"""Draft layouts for Figure 2 with aligned panel edges (options A and B).

Panels a-d are drawn in one matplotlib figure with axes placed in inches, so left and right edges line up
across rows. Panel e keeps the existing bitmap (CytoScan HD track is a rescaled image) extracted from
Figure_2.pptx slide 1. Data are read from supplementary.tex as in fig2_phasing.py and fig2_loh.py.
Writes drafts/fig2_layout_A.png and drafts/fig2_layout_B.png.
"""
import os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, '..', '..', 'supplementary.tex')).read()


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
fracs, ser, pcn = [], {t: [] for t in TOOLS}, {t: [] for t in TOOLS}
for c in table_rows('tab:hg008-phasing'):
    if len(c) == 4 and re.match(r'^[0-9.]+$', c[0]) and c[1] in TOOLS:
        f = float(c[0])
        if f not in fracs:
            fracs.append(f)
        ser[c[1]].append(float(c[2]))
        pcn[c[1]].append(float(c[3]))
n50, datasets = {t: {} for t in TOOLS}, []
for c in table_rows('tab:phasing-performance'):
    if len(c) == 6 and c[1] in TOOLS and re.match(r'^[0-9]+$', c[4]):
        ds = c[0].replace('\\_', ' ')
        if ds not in datasets:
            datasets.append(ds)
        n50[c[1]][ds] = int(c[4]) / 1e6
assert len(datasets) == 8 and len(fracs) == 5

i = src.index('\\label{tab:loh_summary}')
body = src[i:src.index('\\end{tabular}', i)].split('\\midrule', 1)[1]
L = {}
for l in body.splitlines():
    if l.count('&') == 5:
        c = [x.strip() for x in l.strip().rstrip('\\').split('&')]
        L[(c[0].replace('\\_', '_'), c[1])] = (float(c[2]), int(c[5]))
LDS = ['COLO829_ONT', 'COLO829_NYGC', 'H1437_UCSC', 'H2009_UCSC',
       'HCC1395_HKU', 'HCC1395_NYGC', 'HCC1937_UCSC', 'HCC1954_UCSC']
LM = ['ASCAT (T+N)', 'ASCAT (TO)', 'LongPhase-TO (ClairS-TO)', 'LongPhase-TO (DeepSomatic-TO)']
LC = ['#555555', '#bdbdbd', '#3B4992', '#EE0000']
assert all((d, m) in L for d in LDS for m in LM)

plt.rcParams.update({
    'font.family': 'Arial', 'font.size': 6.5, 'axes.linewidth': 0.6,
    'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
    'axes.titlesize': 6.5,
})
ST = {
    'HapCUT2': dict(c='#9a9a9a', m='^', ls='--', fc='white'),
    'WhatsHap': dict(c='#9a9a9a', m='s', ls=':', fc='white'),
    'LongPhase': dict(c='#555555', m='D', ls='-', fc='white'),
    'LongPhase-TO': dict(c='#EE0000', m='o', ls='-', fc='#EE0000'),
}
W = 7.1
X0, X1 = 0.42, 3.95      # left column: axes left edge, right edge
X2, X3 = 4.95, 6.55      # right column: axes left edge (after dataset labels), right edge
img = plt.imread(os.path.join(HERE, 'e_ideogram.png'))
img = img[:, : int(img.shape[1] * (1 - 0.0476))]
leg = plt.imread(os.path.join(HERE, 'e_legend.png'))


def ax_in(fig, H, x, y, w, h):
    return fig.add_axes([x / W, y / H, w / W, h / H])


def letter(fig, H, x, y, s):
    fig.text(x / W, y / H, s, fontsize=9, fontweight='bold', va='top', ha='left')


def row_ab(fig, H, top):
    h = 1.5
    y = top - 0.22 - h
    wa = (X1 - X0 - 0.55) / 2
    for k, (vals, ylab) in enumerate([(ser, 'Switch error rate (%)'), (pcn, 'Phase-correct N50 (Mb)')]):
        ax = ax_in(fig, H, X0 + k * (wa + 0.55), y, wa, h)
        for t in TOOLS:
            s = ST[t]
            ax.plot(fracs, vals[t], color=s['c'], marker=s['m'], ls=s['ls'], mfc=s['fc'], mec=s['c'],
                    ms=3.2, lw=1.3 if t == 'LongPhase-TO' else 0.8, label=t,
                    zorder=4 if t == 'LongPhase-TO' else 2)
        xt = [0.2, 0.4, 0.6, 0.8, 1.0]
        ax.set_xticks(xt)
        ax.set_xticklabels([f'{v:.1f}' for v in xt])
        ax.set_xlim(0.13, 1.07)
        ax.set_ylim(0, None)
        ax.set_xlabel('Tumor DNA fraction')
        ax.set_ylabel(ylab)
        ax.set_title('HG008 (nanopore)')
        if k == 0:
            ax.legend(fontsize=5.6, loc='upper left', handlelength=2.2, borderaxespad=0.1)
    ax = ax_in(fig, H, X2, y, X3 - X2, h)
    yy = np.arange(len(datasets))[::-1]
    for i, ds in enumerate(datasets):
        base = max(n50[t][ds] for t in TOOLS[:3])
        lo = min(n50[t][ds] for t in TOOLS[:3])
        to = n50['LongPhase-TO'][ds]
        ax.plot([lo, to], [yy[i]] * 2, color='#dddddd', lw=2.0, zorder=1, solid_capstyle='round')
        ax.text(1.03, yy[i], f'{to / base:.1f}×', va='center', ha='left', fontsize=6, color='#EE0000',
                transform=ax.get_yaxis_transform())
    for t in TOOLS:
        s = ST[t]
        ax.scatter([n50[t][ds] for ds in datasets], yy, marker=s['m'], s=13 if t == 'LongPhase-TO' else 10,
                   facecolor=s['fc'], edgecolor=s['c'], lw=0.8, zorder=3)
    ax.set_xscale('log')
    ax.set_xlim(0.2, 45)
    ax.set_xticks([0.3, 1, 3, 10, 30])
    ax.set_xticklabels(['0.3', '1', '3', '10', '30'])
    ax.minorticks_off()
    ax.set_yticks(yy)
    ax.set_yticklabels(datasets)
    ax.set_ylim(-0.6, len(datasets) - 0.4)
    ax.set_xlabel('Block N50 (Mb)')
    ax.set_title('Pure cell lines (nanopore)')
    letter(fig, H, 0.0, top, 'a')
    letter(fig, H, X2 - 0.95, top, 'b')
    return y - 0.42


def bars(ax, k, scale, labels=True, legend=None):
    x = np.arange(len(LDS))
    w = 0.19
    off = np.linspace(-1.5 * w, 1.5 * w, len(LM))
    for j, m in enumerate(LM):
        ax.bar(x + off[j], [L[(d, m)][k] * scale for d in LDS], width=w, color=LC[j], label=m, lw=0)
    ax.set_xticks(x)
    ax.set_xlim(-0.55, len(LDS) - 0.45)
    if labels:
        ax.set_xticklabels([d.replace('_', ' ') for d in LDS], rotation=35, ha='right')
    else:
        ax.set_xticklabels([])
    if legend:
        ax.legend(fontsize=5.6, ncol=legend, loc='upper left', handlelength=1.2, columnspacing=1.0,
                  borderaxespad=0.1)


def row_e(fig, H, top):
    w = W - 0.1
    h = w * img.shape[0] / img.shape[1]
    ax = ax_in(fig, H, 0.1, top - 0.15 - h, w, h)
    ax.imshow(img, interpolation='lanczos')
    ax.axis('off')
    lw = 3.6
    lh = lw * leg.shape[0] / leg.shape[1]
    ax2 = ax_in(fig, H, (W - lw) / 2, top - 0.15 - h - 0.08 - lh, lw, lh)
    ax2.imshow(leg, interpolation='lanczos')
    ax2.axis('off')
    letter(fig, H, 0.0, top, 'e')
    return top - 0.15 - h - 0.08 - lh - 0.05


def height_e():
    w = W - 0.1
    return 0.15 + w * img.shape[0] / img.shape[1] + 0.08 + 3.6 * leg.shape[0] / leg.shape[1] + 0.05


def option_A():
    H = 0.05 + 2.14 + 0.1 + 0.22 + 1.45 + 0.62 + height_e()
    fig = plt.figure(figsize=(W, H))
    top = H - 0.05
    y = row_ab(fig, H, top) - 0.1
    h = 1.45
    yb = y - 0.22 - h
    ax = ax_in(fig, H, X0, yb, X1 - X0, h)
    bars(ax, 1, 1e-6, legend=2)
    ax.set_ylabel('LOH N50 (Mb)')
    ax.set_ylim(0, 95)
    ax = ax_in(fig, H, X2, yb, X3 - X2, h)
    bars(ax, 0, 1e-2)
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    ax.set_ylim(0, 0.72)
    ax.set_ylabel('LOH burden')
    letter(fig, H, 0.0, y, 'c')
    letter(fig, H, X2 - 0.95, y, 'd')
    row_e(fig, H, yb - 0.62)
    return fig


def option_B():
    H = 0.05 + 2.14 + 0.1 + 0.22 + 0.95 + 0.12 + 0.95 + 0.62 + height_e()
    fig = plt.figure(figsize=(W, H))
    top = H - 0.05
    y = row_ab(fig, H, top) - 0.1
    h = 0.95
    y1 = y - 0.22 - h
    ax = ax_in(fig, H, X0, y1, X3 - X0, h)
    bars(ax, 1, 1e-6, labels=False, legend=4)
    ax.set_ylabel('LOH N50 (Mb)')
    ax.set_ylim(0, 95)
    y2 = y1 - 0.12 - h
    ax = ax_in(fig, H, X0, y2, X3 - X0, h)
    bars(ax, 0, 1e-2)
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    ax.set_ylim(0, 0.72)
    ax.set_ylabel('LOH burden')
    letter(fig, H, 0.0, y, 'c')
    letter(fig, H, 0.0, y1 - 0.02, 'd')
    row_e(fig, H, y2 - 0.62)
    return fig


for name, fn in [('A', option_A), ('B', option_B)]:
    fig = fn()
    out = os.path.join(HERE, f'fig2_layout_{name}.png')
    fig.savefig(out, dpi=300, facecolor='white')
    print('Saved', out, fig.get_size_inches())
