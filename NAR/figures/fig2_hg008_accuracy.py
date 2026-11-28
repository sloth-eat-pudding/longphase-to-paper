"""Generate Figure 2(a): HG008 phasing accuracy (Switch Error Rate and Phase-Correct N50) from supplementary.tex tab:hg008-phasing."""
import os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
SUPP = os.path.join(HERE, '..', 'supplementary.tex')

src = open(SUPP).read()
i = src.index('\\label{tab:hg008-phasing}')
j = src.index('\\end{table}', i)

TOOLS = ['HapCUT2', 'WhatsHap', 'LongPhase', 'LongPhase-TO']
COLORS = {'HapCUT2': '#4477AA', 'WhatsHap': '#EE6677', 'LongPhase': '#228833', 'LongPhase-TO': '#CCBB44'}
MARKERS = {'HapCUT2': '^', 'WhatsHap': 's', 'LongPhase': 'D', 'LongPhase-TO': 'o'}
FRACS = []
ser = {t: [] for t in TOOLS}
pcn50 = {t: [] for t in TOOLS}

for l in src[i:j].splitlines():
    c = [x.strip() for x in l.strip().rstrip('\\').split('&')]
    if len(c) == 4 and re.match(r'^[0-9.]+$', c[0]) and c[1] in TOOLS:
        fr = float(c[0])
        if fr not in FRACS:
            FRACS.append(fr)
        ser[c[1]].append(float(c[2]))
        pcn50[c[1]].append(float(c[3]))

plt.rcParams.update({'font.family': 'Arial', 'font.size': 10, 'axes.linewidth': 0.9})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.0, 4.9), gridspec_kw=dict(wspace=0.28))

for ax, vals, ylab, title, ylim in [
    (ax1, ser, 'Switch error rate (%)', 'HG008 switch error rate', (0, 0.54)),
    (ax2, pcn50, 'Phase-correct N50 (Mb)', 'HG008 phase-correct N50', (0, 3.85)),
]:
    for t in TOOLS:
        lw = 2.4 if t == 'LongPhase-TO' else 1.7
        ms = 6.5 if t == 'LongPhase-TO' else 5.2
        zo = 4 if t == 'LongPhase-TO' else 3
        ax.plot(FRACS, vals[t], color=COLORS[t], marker=MARKERS[t], lw=lw, ms=ms,
                markeredgecolor='white', markeredgewidth=0.6, label=t, zorder=zo)
    ax.set_xlabel('Expected tumor DNA fraction', fontweight='bold', labelpad=6)
    ax.set_ylabel(ylab, fontweight='bold', labelpad=6)
    ax.set_title(title, fontweight='bold', fontsize=10.5, pad=8)
    ax.set_xticks([0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlim(0.15, 1.05)
    ax.set_ylim(*ylim)
    ax.grid(True, axis='y', linewidth=0.35, color='#dddddd')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

handles, labels = ax1.get_legend_handles_labels()
fig.legend(handles, labels, loc='upper center', bbox_to_anchor=(0.52, 1.01), ncol=4,
           frameon=False, prop={'weight': 'bold', 'size': 9.5}, columnspacing=1.4)
fig.subplots_adjust(top=0.84, bottom=0.14, left=0.09, right=0.98)

out_png = os.path.join(HERE, '..', 'hg008_phasing_accuracy.png')
fig.savefig(out_png, dpi=600, bbox_inches='tight', facecolor='white')
print('Saved', out_png)
