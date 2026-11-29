"""Supplementary Figure (fig:block-sum): total phased block length per tool on the eight nanopore datasets.

Reads supplementary.tex: tab:phasing-performance (block sum). Writes NAR/block_sum_grouped_bar.png.
Style kept from the root Block_sum.py, which had hardcoded values.
"""
import os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, '..', 'supplementary.tex')).read()
i = src.index('\\label{tab:phasing-performance}')
TOOLS = ['HapCUT2', 'WhatsHap', 'LongPhase', 'LongPhase-TO']
bs, samples = {t: {} for t in TOOLS}, []
for l in src[i:src.index('\\end{tabular}', i)].splitlines():
    c = [x.strip() for x in l.strip().rstrip('\\').split('&')]
    if len(c) == 6 and c[1] in TOOLS and re.match(r'^[0-9]+$', c[5]):
        ds = c[0].replace('\\_', '_')
        if ds not in samples:
            samples.append(ds)
        bs[c[1]][ds] = int(c[5]) / 1e6
assert len(samples) == 8

x = np.arange(len(samples))
width = 0.2
fig, ax = plt.subplots(figsize=(9, 5))
colors = ['#4477AA', '#EE6677', '#228833', '#CCBB44']
for k, t in enumerate(TOOLS):
    ax.bar(x + (k - 1.5) * width, [bs[t][d] for d in samples], width, label=t, color=colors[k])
ax.set_ylabel('Block sum (Mbp)', labelpad=10, fontweight='bold')
ax.set_xticks(x)
ax.set_xticklabels(samples, rotation=35, ha='right')
ax.set_ylim(bottom=1800, top=3000)
ax.yaxis.set_major_formatter(FuncFormatter(lambda v, p: f'{int(v):,}'))
ax.grid(True, axis='y', linewidth=0.2)
ax.legend(frameon=False, ncol=4, prop={'weight': 'bold'}, loc='upper center')
plt.tight_layout()
out = os.path.join(HERE, '..', 'block_sum_grouped_bar.png')
plt.savefig(out, dpi=600, bbox_inches='tight', facecolor='white')
print('Saved', out)
