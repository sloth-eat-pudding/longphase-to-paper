"""Figure 2(c,d): LOH N50 and LOH burden of ASCAT and LongPhase-TO on the eight nanopore cell-line datasets.

Reads supplementary.tex: tab:loh_summary (chr1-22, burden = LOH sum / 2,875,001,522; ASCAT with gamma = 1).
Writes figures/fig2c_loh_n50.png and figures/fig2d_loh_burden.png, which are placed in Figure_2.pptx.
Style kept from the original panels (root LOH_N50.py and LOH_burden.py), which had hardcoded values.
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, '..', 'supplementary.tex')).read()
i = src.index('\\label{tab:loh_summary}')
body = src[i:src.index('\\end{tabular}', i)].split('\\midrule', 1)[1]
T = {}
for l in body.splitlines():
    if l.count('&') == 5:
        c = [x.strip() for x in l.strip().rstrip('\\').split('&')]
        T[(c[0].replace('\\_', '_'), c[1])] = (float(c[2]), int(c[5]))

DATASETS = ['COLO829_ONT', 'COLO829_NYGC', 'H1437_UCSC', 'H2009_UCSC',
            'HCC1395_HKU', 'HCC1395_NYGC', 'HCC1937_UCSC', 'HCC1954_UCSC']
METHODS = ['ASCAT (T+N)', 'ASCAT (TO)', 'LongPhase-TO (ClairS-TO)', 'LongPhase-TO (DeepSomatic-TO)']
COLORS = ['#332288', '#88CCEE', '#CC6677', '#DDCC77']
assert all((d, m) in T for d in DATASETS for m in METHODS)

x = np.arange(len(DATASETS))
w = 0.18
off = np.linspace(-1.5 * w, 1.5 * w, len(METHODS))


def panel(k, ylabel, scale, out, burden):
    fig, ax = plt.subplots(figsize=(9, 5))
    for j, m in enumerate(METHODS):
        ax.bar(x + off[j], [T[(d, m)][k] * scale for d in DATASETS], width=w, label=m, color=COLORS[j])
    ax.set_xticks(x)
    ax.set_xticklabels(DATASETS, rotation=35, ha='right')
    ax.set_ylabel(ylabel, labelpad=10, fontweight='bold')
    if burden:
        ax.yaxis.set_major_formatter(PercentFormatter(1.0))
        ax.set_ylim(0, 0.75)
        ax.grid(axis='y', linestyle=':', linewidth=0.6)
        ax.legend(frameon=False, ncol=1, prop={'weight': 'bold'})
    else:
        ax.grid(True, axis='y', linewidth=0.2)
        ax.legend(frameon=False, ncol=2, prop={'weight': 'bold'})
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, out), dpi=300, bbox_inches='tight', facecolor='white')
    print('Saved', out)


panel(1, 'LOH N50 (Kbp)', 1e-3, 'fig2c_loh_n50.png', False)
panel(0, 'LOH Burden (%)', 1e-2, 'fig2d_loh_burden.png', True)
