"""Measure the tracks of the original Figure 2(e) bitmaps into coordinates, so panel e can be redrawn in Python.

Sources (cropped out of the old Figure_2.pptx):
  fig2e_chr1-22_hires.png  5010 px wide, chr1-22, tracks Reference / CytoScan HD / LongPhase-TO / ASCAT (TO)
  fig2e_chr1-Y_lowres.png  1438 px wide, chr1-Y, tracks Reference / CytoScan HD / LongPhase-TO (only source of X, Y)

Each chromosome frame spans 0..chromosome length (hg38, hgTables.bed) at one common scale (about 4.87 px/Mb in the
high-resolution image, about 1.4 px/Mb in the low-resolution one). For each track, a pixel column counts as colored
when at least FRAC of the central rows of the track have the track color. Runs of colored columns are converted to
bp. Writes fig2e_tracks.tsv (chrom, track, start, end, kind = bar or glyph) and fig2e_palette.tsv (cytoband stain -> RGB of the original).
"""
import os
import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..', '..', '..')
clen, bands = {}, {}
for l in open(os.path.join(ROOT, 'hgTables.bed')):
    if l.startswith('#'):
        continue
    c, a, b, _, st = l.rstrip('\n').split('\t')[:5]
    bands.setdefault(c, []).append((int(a), int(b), st))
    clen[c] = max(clen.get(c, 0), int(b))


def load(fn):
    return np.asarray(Image.open(os.path.join(HERE, fn)).convert('RGB')).astype(int)


def frames_hires(a):
    blk = a.max(axis=2) < 64
    out = []
    for x0 in (374, 2070, 3766):
        ys = [y for y in range(blk.shape[0]) if blk[y, x0:x0 + 160].all()]
        lines = [y for k, y in enumerate(ys) if k == 0 or y - ys[k - 1] > 2]
        for t, b in zip(lines[0::2], lines[1::2]):
            vert = np.where(blk[t:b + 1, x0:x0 + 1300].mean(axis=0) > 0.95)[0]
            out.append((x0, t, x0 + int(vert.max()), b))
    out.sort(key=lambda f: (f[1], f[0]))
    assert len(out) == 22
    return {f'chr{k + 1}': f for k, f in enumerate(out)}


def is_blue(p):
    R, G, B = p[..., 0], p[..., 1], p[..., 2]
    return (B > 200) & (R < 190) & (G < 190) & (abs(R - G) < 40)


def is_purple(p):
    R, G, B = p[..., 0], p[..., 1], p[..., 2]
    return (R - G > 50) & (B - G > 50)


def runs(mask):
    out, s = [], None
    for i, v in enumerate(mask):
        if v and s is None:
            s = i
        elif not v and s is not None:
            out.append((s, i))
            s = None
    if s is not None:
        out.append((s, len(mask)))
    return out


FRAC = {'cytoscan': 0.30, 'longphase_to': 0.50}
GLYPH_MB = 2.6e6     # width of the ChAS LOH glyph (about 13 px at 4.87 px/Mb)


def measure(a, chrom, x0, t, x1, b, ntrack):
    """Inner frame: columns x0+2 .. x1-2 (2 px border), rows t+2 .. b-1."""
    xi0, xi1 = x0 + 2, x1 - 1           # inner span, x1-1 is the first border column on the right
    yi0, yi1 = t + 2, b
    th = (yi1 - yi0) / ntrack
    L = clen[chrom]
    px = xi1 - xi0
    res = []
    bp = lambda v: int(round(v / px * L))
    # LongPhase-TO: plain bars
    r0, r1 = int(round(yi0 + 2.2 * th)), int(round(yi0 + 2.8 * th))
    frac = is_blue(a[r0:r1, xi0:xi1]).mean(axis=0)
    for s, e in runs(frac >= FRAC['longphase_to']):
        res.append((chrom, 'longphase_to', bp(s), bp(e), 'bar'))
    # CytoScan HD: rounded bars and hourglass glyphs. Abutting bars and adjacent glyphs show a dip in the
    # full-height purple fraction where their rounded corners meet; split there. A piece no wider than the
    # glyph (GLYPH_PX) is a glyph-only call.
    r0, r1 = int(round(yi0 + 1.05 * th)), int(round(yi0 + 1.95 * th))
    ff = is_purple(a[r0:r1, xi0:xi1]).mean(axis=0)
    glyph_px = GLYPH_MB * px / L
    for s, e in runs(ff >= FRAC['cytoscan']):
        cuts = [s]
        for j in range(s + 3, e - 3):
            if ff[j] < 0.85 and ff[j] <= ff[j - 1] and ff[j] <= ff[j + 1] \
                    and ff[max(s, j - 8):j].max() > 0.9 and ff[j + 1:min(e, j + 9)].max() > 0.9:
                if j - cuts[-1] > 3:
                    cuts.append(j)
        cuts.append(e)
        for a_, b_ in zip(cuts[:-1], cuts[1:]):
            kind = 'glyph' if (b_ - a_) <= 1.45 * glyph_px else 'bar'
            res.append((chrom, 'cytoscan', bp(a_), bp(b_), kind))
    # palette sample from the Reference track (band centers wider than 4 px)
    pal = []
    r0 = int(round(yi0 + 0.25 * th)); r1 = int(round(yi0 + 0.75 * th))
    for s, e, st in bands[chrom]:
        c0 = xi0 + s / L * px; c1 = xi0 + e / L * px
        if c1 - c0 >= 6:
            m = a[r0:r1, int(c0) + 2:int(c1) - 1].reshape(-1, 3)
            pal.append((st, tuple(np.median(m, axis=0).astype(int))))
    return res, pal, px / L * 1e6


def main():
    hi = load('fig2e_chr1-22_hires.png')
    lo = load('fig2e_chr1-Y_lowres.png')
    rows, pals, scales = [], [], {}
    for c, (x0, t, x1, b) in frames_hires(hi).items():
        r, p, sc = measure(hi, c, x0, t, x1, b, 4)
        rows += r; pals += p; scales[c] = sc
    for c, (x0, x1) in {'chrX': (594, 812), 'chrY': (1081, 1160)}.items():
        r, p, sc = measure(lo, c, x0 - 1, 875, x1 + 1, 941, 3)
        rows += r; scales[c] = sc
    with open(os.path.join(HERE, 'fig2e_tracks.tsv'), 'w') as fh:
        fh.write('# measured from the original Figure 2(e) bitmaps by extract_fig2e_tracks.py\n')
        fh.write('#chrom\ttrack\tstart\tend\tkind\n')
        for r in rows:
            fh.write('\t'.join(map(str, r)) + '\n')
    stains = {}
    for st, rgb in pals:
        stains.setdefault(st, []).append(rgb)
    with open(os.path.join(HERE, 'fig2e_palette.tsv'), 'w') as fh:
        fh.write('#stain\tR\tG\tB\tn\n')
        for st, v in sorted(stains.items()):
            m = np.median(np.array(v), axis=0).astype(int)
            fh.write(f'{st}\t{m[0]}\t{m[1]}\t{m[2]}\t{len(v)}\n')
    print('px/Mb', {k: round(v, 3) for k, v in scales.items()})
    print(len(rows), 'segments')


if __name__ == '__main__':
    main()
