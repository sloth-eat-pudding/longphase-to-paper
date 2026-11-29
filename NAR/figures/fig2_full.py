"""Figure 2 (a-e) in one matplotlib script. Replaces Figure_2.pptx.

Panels a-d read supplementary.tex. Panel e is drawn from coordinates measured off the original panel e bitmap
(figures/fig2e_source/extract_fig2e_tracks.py -> fig2e_tracks.tsv, fig2e_palette.tsv) and hg38 cytobands.
The ChAS decorations of the original (hourglass icons, cyan baseline, rounded ends) are not drawn: short calls drawn as
icons become narrow bars at the icon center.
Writes NAR/Figure_2.pdf and figures/fig2_full.png. Layout: a-b top row, c and d stacked, e full width.
"""
import os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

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
def ax_in(fig, H, x, y, w, h):
    return fig.add_axes([x / W, y / H, w / W, h / H])


def letter(fig, H, x, y, s):
    fig.text(x / W, y / H, s, fontsize=9, fontweight='bold', va='top', ha='left')


AX = {}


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
        AX['a%d' % k] = ax
        if k == 0:
            ax.legend(fontsize=5.6, loc='upper left', handlelength=2.2, borderaxespad=0.1)
    ax = ax_in(fig, H, X2, y, X3 - X2, h)
    yy = np.arange(len(datasets))[::-1]
    for i, ds in enumerate(datasets):
        base = max(n50[t][ds] for t in TOOLS[:3])
        lo = min(n50[t][ds] for t in TOOLS[:3])
        to = n50['LongPhase-TO'][ds]
        ax.plot([lo, to], [yy[i]] * 2, color='#dddddd', lw=2.0, zorder=1, solid_capstyle='round')
        ax.text(1.0, yy[i], f'{to / base:.1f}×', va='center', ha='right', fontsize=6, color='#EE0000',
                transform=ax.get_yaxis_transform())
    for t in TOOLS:
        s = ST[t]
        ax.scatter([n50[t][ds] for ds in datasets], yy, marker=s['m'], s=13 if t == 'LongPhase-TO' else 10,
                   facecolor=s['fc'], edgecolor=s['c'], lw=0.8, zorder=3)
    ax.set_xscale('log')
    ax.set_xlim(0.2, 160)
    ax.set_xticks([0.3, 1, 3, 10, 30])
    ax.set_xticklabels(['0.3', '1', '3', '10', '30'])
    ax.minorticks_off()
    ax.set_yticks(yy)
    ax.set_yticklabels(datasets)
    ax.set_ylim(-0.6, len(datasets) - 0.4)
    ax.set_xlabel('Block N50 (Mb)')
    ax.set_title('Pure cell lines (nanopore)')
    AX['b'] = ax
    fig.text((X0 + X1) / 2 / W, (y + h + 6 / 72) / H, 'HG008 (nanopore)', ha='center', va='baseline',
             fontsize=6.5)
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



ROOT = os.path.join(HERE, '..', '..')
BANDC = {'gneg': 'white', 'gpos25': '#d0d0d0', 'gpos50': '#a0a0a0', 'gpos75': '#686868',
         'gpos100': 'black', 'gvar': '#e2e2e2', 'stalk': '#b0b0b0', 'acen': '#d62728'}
bands, clen = {}, {}
for l in open(os.path.join(ROOT, 'hgTables.bed')):
    if l.startswith('#'):
        continue
    c, a, b, _, st = l.rstrip('\n').split('\t')[:5]
    bands.setdefault(c, []).append((int(a), int(b), st))
    clen[c] = max(clen.get(c, 0), int(b))


def read_bed(p, cols=(0, 1, 2)):
    out = {}
    for l in open(p):
        if l.startswith('#') or not l.strip():
            continue
        f = l.split()
        out.setdefault(f[cols[0]], []).append((int(f[cols[1]]), int(f[cols[2]])))
    return out


CHROMS = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY']
NROW, TH, TG, MINGAP = 5, 0.105, 0.0, 0.12   # rows, track height, gap between tracks, min gap between chromosomes (in)
ROWH = 0.13 + 3 * TH + 2 * TG + 0.1


def pack_rows(lens, k, avail):
    """Split the ordered chromosomes into k rows with the most even spacing after justification."""
    import itertools
    best = None
    for cuts in itertools.combinations(range(1, len(lens)), k - 1):
        cs = (0,) + cuts + (len(lens),)
        rows = [list(range(cs[r], cs[r + 1])) for r in range(k)]
        bpin = min((avail - MINGAP * (len(r) - 1)) / sum(lens[i] for i in r) for r in rows)
        g = max((avail - sum(lens[i] for i in r) * bpin) / max(len(r) - 1, 1) for r in rows)
        if best is None or g < best[0]:
            best = (g, rows)
    return best[1]


SRC = os.path.join(HERE, 'fig2e_source')
# Track coordinates and cytoband colors measured from the original panel e bitmap (extract_fig2e_tracks.py).
TRACKS = {}
for l in open(os.path.join(SRC, 'fig2e_tracks.tsv')):
    if l.startswith('#'):
        continue
    c, tr, a, b, kind = l.split()
    TRACKS.setdefault((c, tr), []).append((int(a), int(b), kind))
PAL = {}
for l in open(os.path.join(SRC, 'fig2e_palette.tsv')):
    if not l.startswith('#'):
        st, r, g, b, _ = l.split()
        PAL[st] = (int(r) / 255, int(g) / 255, int(b) / 255)
PURPLE, BLUE = '#870F85', '#807FFE'   # sampled from the original


MIN_PT = 0.4            # minimum drawn width of a segment (pt), so short calls stay visible in print


def draw_chrom(ax, c, w_in, h_in):
    L = clen[c]
    ax.set_xlim(0, L)
    ax.set_ylim(0, 3)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(0.5)
        sp.set_zorder(5)
    for a, b, st in bands[c]:                                    # Reference (top)
        ax.add_patch(plt.Rectangle((a, 2), b - a, 1, fc=PAL.get(st, BANDC[st]), lw=0))
    wmin = MIN_PT / 72 * L / w_in                                # MIN_PT in bp
    for track, y0, col in (('cytoscan', 1, PURPLE), ('longphase_to', 0, BLUE)):
        for a, b, kind in TRACKS.get((c, track), []):
            if kind == 'glyph':
                # The original drew a short CytoScan call as a ChAS hourglass icon of fixed width. Only its
                # position is data, so draw a narrow bar at the icon center.
                xc = (a + b) / 2
                a, b = xc - wmin / 2, xc + wmin / 2
            elif b - a < wmin:
                xc = (a + b) / 2
                a, b = xc - wmin / 2, xc + wmin / 2
            ax.add_patch(plt.Rectangle((a, y0), b - a, 1, fc=col, lw=0, zorder=2))


def row_e(fig, H, top):
    lens = [clen[c] for c in CHROMS]
    avail = X3 - X0
    rows = pack_rows(lens, NROW, avail)
    bpin = min((avail - MINGAP * (len(r) - 1)) / sum(lens[i] for i in r) for r in rows)
    th3 = 3 * TH + 2 * TG
    for ri, r in enumerate(rows):
        used = sum(lens[i] for i in r) * bpin
        gap = (avail - used) / (len(r) - 1) if len(r) > 1 else 0
        x = X0
        yt = top - 0.17 - ri * ROWH
        for i in r:
            c = CHROMS[i]
            w = lens[i] * bpin
            fig.text(x / W, yt / H, c.replace('chr', 'Chr '), fontsize=6.3, va='top', ha='left')
            ax = ax_in(fig, H, x, yt - 0.13 - th3, w, th3)
            AX['e_' + c] = ax
            draw_chrom(ax, c, w, th3)
            x += w + gap
    yb = top - 0.17 - NROW * ROWH + 0.02
    handles = [plt.Rectangle((0, 0), 1, 1, fc='white', ec='black', lw=0.4),
               plt.Rectangle((0, 0), 1, 1, fc=PURPLE), plt.Rectangle((0, 0), 1, 1, fc=BLUE)]
    fig.legend(handles, ['Reference cytobands (top)', 'CytoScan HD LOH (middle)', 'LongPhase-TO LOH (bottom)'],
               loc='upper center', bbox_to_anchor=((X0 + X3) / 2 / W, yb / H), ncol=3, fontsize=6,
               handlelength=1.4, columnspacing=2.0, frameon=False)
    AX['e_top'] = top - 0.17
    return yb - 0.2


def height_e():
    return 0.17 + NROW * ROWH + 0.22


def place_letters(fig, H):
    r = fig.canvas.get_renderer()
    bb = lambda a: a.get_tightbbox(r).transformed(fig.dpi_scale_trans.inverted())
    xl = min(bb(AX[k]).x0 for k in ('a0', 'c', 'd')) - 0.02
    xb = bb(AX['b']).x0 - 0.02
    ytop = AX['b'].get_position().y1 * H + 0.07
    for s, x, y in [('a', xl, ytop), ('b', xb, ytop), ('c', xl, bb(AX['c']).y1 + 0.02),
                    ('d', xl, AX['d'].get_position().y1 * H + 0.02), ('e', xl, AX['e_top'] + 0.02)]:
        fig.text(x / W, y / H, s, fontsize=9, fontweight='bold', va='bottom', ha='left')
    # top row letters sit on the title baseline row


def build():
    H = 0.05 + 2.14 + 0.1 + 0.22 + 0.95 + 0.12 + 0.95 + 0.62 + height_e()
    fig = plt.figure(figsize=(W, H))
    top = H - 0.05
    y = row_ab(fig, H, top) - 0.1
    h = 0.95
    y1 = y - 0.22 - h
    ax = ax_in(fig, H, X0, y1, X3 - X0, h)
    bars(ax, 1, 1e-6, labels=False, legend=4)
    AX['c'] = ax
    ax.set_ylabel('LOH N50 (Mb)')
    ax.set_ylim(0, 95)
    y2 = y1 - 0.12 - h
    ax = ax_in(fig, H, X0, y2, X3 - X0, h)
    bars(ax, 0, 1e-2)
    AX['d'] = ax
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    ax.set_ylim(0, 0.72)
    ax.set_ylabel('LOH burden')
    row_e(fig, H, y2 - 0.62)
    place_letters(fig, H)
    return fig


fig = build()
fig.savefig(os.path.join(HERE, '..', 'Figure_2.pdf'), dpi=600, facecolor='white')
fig.savefig(os.path.join(HERE, 'fig2_full.png'), dpi=400, facecolor='white')
print('Saved Figure_2.pdf', fig.get_size_inches())
