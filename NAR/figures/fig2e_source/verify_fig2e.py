"""Check the Python-drawn Figure 2(e) against the original bitmap, chromosome by chromosome.

Renders Figure 2 from fig2_full.py at high dpi, crops each chromosome frame of panel e, resizes the matching
original frame to the same pixel size, and compares column by column:
  - Reference: cytoband class (white / gray levels / black / red) of each column
  - CytoScan HD: purple present or not (bars; each short call drawn as an icon in the original is checked
    for a narrow purple bar at the icon center)
  - LongPhase-TO: blue present or not
Prints the percentage of agreeing columns per track and chromosome, and writes a side-by-side image
(verify_fig2e.png: original above, new below, for every chromosome).
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, '..', 'fig2_full.py')
sys.path.insert(0, HERE)
import extract_fig2e_tracks as ex

src = open(FIG).read()
src = src[:src.index('fig = build()')]
g = {'__file__': FIG, '__name__': 'fig2'}
exec(src, g)
DPI = 600
fig = g['build']()
fig.set_dpi(DPI)
fig.canvas.draw()
new = np.asarray(fig.canvas.buffer_rgba())[:, :, :3].astype(int)
Hpx = new.shape[0]

hi = ex.load('fig2e_chr1-22_hires.png')
lo = ex.load('fig2e_chr1-Y_lowres.png')
fr = ex.frames_hires(hi)
orig = {c: hi[t + 2:b, x0 + 2:x1 - 1] for c, (x0, t, x1, b) in fr.items()}
for c, (x0, x1) in {'chrX': (594, 812), 'chrY': (1081, 1160)}.items():
    orig[c] = lo[877:941, x0 + 1:x1]


def ref_class(p):
    v = p.mean(axis=-1)
    red = (p[..., 0] > 200) & (p[..., 1] < 80)
    cls = np.digitize(v, [32, 96, 160, 208, 240])  # black, 64, 128, 192, 224, white
    cls[red] = 9
    return cls


def column_mode(cls):
    out = np.zeros(cls.shape[1], int)
    for j in range(cls.shape[1]):
        out[j] = np.bincount(cls[:, j]).argmax()
    return out


rows, tiles, icons = [], [], []
for c in g['CHROMS']:
    ax = g['AX']['e_' + c]
    bb = ax.get_window_extent()
    x0, x1 = int(round(bb.x0)) + 2, int(round(bb.x1)) - 2
    y0, y1 = Hpx - int(round(bb.y1)) + 2, Hpx - int(round(bb.y0)) - 2
    n = new[y0:y1, x0:x1]
    o = orig[c]
    ntr = 4 if c not in ('chrX', 'chrY') else 3
    th = o.shape[0] / ntr
    o3 = o[:int(round(3 * th))]                      # drop the ASCAT track of the high-resolution original
    o3 = np.asarray(Image.fromarray(o3.astype(np.uint8)).resize((n.shape[1], n.shape[0]), Image.NEAREST)).astype(int)
    tn = n.shape[0] / 3
    res = [c]
    for k, (name, fn) in enumerate([('ref', None), ('cytoscan', ex.is_purple), ('lpto', ex.is_blue)]):
        r0, r1 = int(k * tn + 0.25 * tn), int(k * tn + 0.75 * tn)
        if fn is None:
            a, b = column_mode(ref_class(o3[r0:r1])), column_mode(ref_class(n[r0:r1]))
        else:
            fr_ = 0.3 if name == 'cytoscan' else 0.5
            a, b = fn(o3[r0:r1]).mean(axis=0) >= fr_, fn(n[r0:r1]).mean(axis=0) >= fr_
            if name == 'cytoscan':
                # icons of the original are drawn as narrow bars: compare bars only, check icons by center
                keep = np.ones(a.size, bool)
                for s_, e_, kind in g['TRACKS'].get((c, 'cytoscan'), []):
                    if kind == 'glyph':
                        L = g['clen'][c]
                        j0, j1 = int(s_ / L * a.size) - 2, int(np.ceil(e_ / L * a.size)) + 2
                        keep[max(0, j0):j1] = False
                        jc = min(a.size - 1, int((s_ + e_) / 2 / L * a.size))
                        icons.append((c, bool(b[max(0, jc - 1):jc + 2].any())))
                a, b = a[keep], b[keep]
        edge = np.zeros(a.size, bool)                  # columns within 1 px of a change in either image
        for z in (a, b):
            ch = np.where(z[1:] != z[:-1])[0]
            for d in (-1, 0, 1, 2):
                edge[np.clip(ch + d, 0, a.size - 1)] = True
        res.append(100 * (a == b).mean())
        res.append(100 * (a == b)[~edge].mean())
    rows.append(res)
    tiles.append(np.vstack([o3, np.full((4, n.shape[1], 3), 255), n, np.full((14, n.shape[1], 3), 255)]))

hdr = ['ref', 'ref_e', 'cyto', 'cyto_e', 'lpto', 'lpto_e']
print('chrom  ' + ' '.join(f'{h:>6s}' for h in hdr) + '   (_e = excluding columns within 1 px of an edge)')
for r in rows:
    print(f'{r[0]:6s} ' + ' '.join(f'{v:6.1f}' for v in r[1:]))
m = np.array([r[1:] for r in rows])
print('mean   ' + ' '.join(f'{v:6.1f}' for v in m.mean(axis=0)))
print('min    ' + ' '.join(f'{v:6.1f}' for v in m.min(axis=0)))
print(f'CytoScan icons drawn as narrow bars at the icon center: {sum(ok for _, ok in icons)} of {len(icons)}')

wmax = max(t.shape[1] for t in tiles)
canvas = np.vstack([np.hstack([t, np.full((t.shape[0], wmax - t.shape[1], 3), 255)]) for t in tiles])
Image.fromarray(canvas.astype(np.uint8)).save(os.path.join(HERE, 'verify_fig2e.png'))
