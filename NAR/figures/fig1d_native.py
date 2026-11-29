"""Build Figure 1(d) as native PowerPoint shapes in NAR/Figure_1.pptx (replaces the panel picture).

Layout fills the panel-d box (content area 4.35 x 3.30 in at slide position 8.57, 3.80 in). Font sizes follow
panels b and c (12-15.5 pt at slide scale). Schematic data only.
Content (author decisions, 2026-11-29): LOH map, haplotype BAF per segment, segment DNA-fraction peak from LOH,
bounded purity x ploidy search, copies per haplotype, output tags. No math, no comparators.
Usage: python fig1d_native.py NAR/Figure_1.pptx
"""
import sys
import numpy as np
from lxml import etree
from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.enum.shapes import MSO_SHAPE, MSO_CONNECTOR
from pptx.enum.dml import MSO_PATTERN
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.dml.color import RGBColor
from pptx.oxml.ns import qn

PX, PY = 8.57, 3.80                 # panel content origin on the slide (in)
FONT = 'Calibri'
C = {k: RGBColor.from_string(v) for k, v in dict(
    hp1='BDD7EE', hp1e='9DC3E6', hp2='C5E0B4', hp2e='A9D18E', blue='2E75B6', green='70AD47', dgreen='5A8F38',
    som='C55A11', lsom='FBE5D6', lblu='DEEBF7', lgrn='E2F0D9', navy='2F5597', ink='262626', mute='7F7F7F',
    grid='D0D0D0', gray='A6A6A6', white='FFFFFF').items()}
# One schematic mixture drives every element: the best fit is a grid candidate (purity P_STAR, ploidy PSI_STAR),
# its tumor DNA fraction F0 centres the band, and the BAF track, implied fractions and copy numbers follow from it.
P_STAR, PSI_STAR = 0.14 + 6 * 0.105, 1.25 + 3 * 0.48          # a grid dot (see the dot loops below)
F0 = P_STAR * PSI_STAR / (P_STAR * PSI_STAR + 2 * (1 - P_STAR))
HALF = 0.05
CN = [(1, 1), (2, 1), (1, 1), (2, 0)]                         # (major, minor) per segment, last = LOH
LOH_I = 3
BOUNDS = [(0.0, 0.25), (0.25, 0.52), (0.52, 0.75), (0.75, 1.0)]
LOH = BOUNDS[LOH_I]


def seg_baf(major, minor, f=F0, psi=PSI_STAR):
    # HP1 carries the major allele: fraction of reads on it, tumor plus diploid normal DNA
    return (f * major / psi + (1 - f) / 2) / (f * (major + minor) / psi + (1 - f))


SEGS = [(a, b, seg_baf(M, m)) for (a, b), (M, m) in zip(BOUNDS, CN)]
FR = [F0 * (1 - 2 * m / PSI_STAR) for M, m in CN]              # implied f_r = 1 - 2R(1-B) for each segment


def E(v):
    return Emu(int(round(v * 914400)))


class Panel:
    def __init__(self, slide):
        self.g = slide.shapes.add_group_shape()
        self.g.name = 'Panel d (native)'
        self.s = self.g.shapes

    # -- primitives (panel coordinates in inches, y downwards)
    def rect(self, x, y, w, h, fill=None, line=None, lw=0.75, shape=MSO_SHAPE.RECTANGLE, radius=None, name=None):
        sh = self.s.add_shape(shape, E(PX + x), E(PY + y), E(w), E(h))
        if radius is not None:
            sh.adjustments[0] = radius
        if fill is None:
            sh.fill.background()
        else:
            sh.fill.solid()
            sh.fill.fore_color.rgb = fill
        if line is None:
            sh.line.fill.background()
        else:
            sh.line.color.rgb = line
            sh.line.width = Pt(lw)
        sh.shadow.inherit = False
        if sh.has_text_frame:
            sh.text_frame.text = ''
        if name:
            sh.name = name
        return sh

    def pill(self, x, y, w, h, fill, line, lw=0.75, hatch=False):
        sh = self.rect(x, y, w, h, fill, line, lw, MSO_SHAPE.ROUNDED_RECTANGLE, radius=0.5)
        if hatch:
            sh.fill.patterned()
            sh.fill.pattern = MSO_PATTERN.WIDE_UPWARD_DIAGONAL
            sh.fill.fore_color.rgb = C['hp2e']
            sh.fill.back_color.rgb = C['white']
        return sh

    def line(self, x0, y0, x1, y1, color, lw=1.0, dash=None, arrow=False):
        cn = self.s.add_connector(MSO_CONNECTOR.STRAIGHT, E(PX + x0), E(PY + y0), E(PX + x1), E(PY + y1))
        cn.line.color.rgb = color
        cn.line.width = Pt(lw)
        ln = cn.line._get_or_add_ln()
        if dash:
            d = etree.SubElement(ln, qn('a:prstDash'))
            d.set('val', dash)
        if arrow:
            t = etree.SubElement(ln, qn('a:tailEnd'))
            t.set('type', 'triangle'); t.set('w', 'med'); t.set('len', 'med')
        return cn

    def poly(self, pts, fill=None, line=None, lw=1.0, close=True, arrow=False):
        pts = [(E(PX + x), E(PY + y)) for x, y in pts]
        b = self.s.build_freeform(pts[0][0], pts[0][1], scale=1.0)
        b.add_line_segments(pts[1:], close=close)
        sh = b.convert_to_shape()
        if fill is None:
            sh.fill.background()
        else:
            sh.fill.solid()
            sh.fill.fore_color.rgb = fill
        if line is None:
            sh.line.fill.background()
        else:
            sh.line.color.rgb = line
            sh.line.width = Pt(lw)
        if arrow:
            ln = sh.line._get_or_add_ln()
            t = etree.SubElement(ln, qn('a:tailEnd'))
            t.set('type', 'triangle'); t.set('w', 'med'); t.set('len', 'med')
        sh.shadow.inherit = False
        return sh

    def curve(self, p0, p1, bend, color, lw=1.25):
        """Quadratic curve from p0 to p1 with an arrowhead; bend moves the control point sideways."""
        (x0, y0), (x1, y1) = p0, p1
        mx, my = (x0 + x1) / 2, (y0 + y1) / 2
        dx, dy = x1 - x0, y1 - y0
        cx, cy = mx - bend * dy, my + bend * dx
        t = np.linspace(0, 1, 30)
        pts = [((1 - u) ** 2 * x0 + 2 * (1 - u) * u * cx + u ** 2 * x1,
                (1 - u) ** 2 * y0 + 2 * (1 - u) * u * cy + u ** 2 * y1) for u in t]
        return self.poly(pts, line=color, lw=lw, close=False, arrow=True)

    def text(self, x, y, w, h, s, size=13, color='ink', bold=False, italic=False, align='c', anchor='m',
             rot=0):
        tb = self.s.add_textbox(E(PX + x), E(PY + y), E(w), E(h))
        tf = tb.text_frame
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
        tf.word_wrap = False
        tf.auto_size = None
        tf.vertical_anchor = {'t': MSO_ANCHOR.TOP, 'm': MSO_ANCHOR.MIDDLE, 'b': MSO_ANCHOR.BOTTOM}[anchor]
        p = tf.paragraphs[0]
        p.alignment = {'l': PP_ALIGN.LEFT, 'c': PP_ALIGN.CENTER, 'r': PP_ALIGN.RIGHT}[align]
        for i, part in enumerate(s.split('\n')):
            if i:
                p = tf.add_paragraph()
                p.alignment = {'l': PP_ALIGN.LEFT, 'c': PP_ALIGN.CENTER, 'r': PP_ALIGN.RIGHT}[align]
                p.line_spacing = 0.9
            r = p.add_run()
            r.text = part
            f = r.font
            f.name, f.size, f.bold, f.italic = FONT, Pt(size), bold, italic
            f.color.rgb = C[color]
        if rot:
            tb.rotation = rot
        return tb

    def dot(self, x, y, d, color):
        return self.rect(x - d / 2, y - d / 2, d, d, color, None, shape=MSO_SHAPE.OVAL)


def kde_curve():
    rng = np.random.default_rng(4)
    g = np.linspace(0, 1, 120)
    fr = np.r_[rng.normal(0.36, 0.08, 40), rng.normal(F0, 0.018, 14)]
    w = np.r_[np.full(40, 0.55), np.full(14, 1.7)]
    d = sum(wi * np.exp(-0.5 * ((g - xi) / 0.035) ** 2) for xi, wi in zip(fr, w))
    return g, d / d.max()


def p_of(psi, f):
    return 2 * f / (psi * (1 - f) + 2 * f)


def build(pres, mode='swarm'):
    slide = pres.slides[0]
    for sh in list(slide.shapes):
        if sh.name in ('PanelD_CopyNumberFit', 'Panel d (native)'):
            sh._element.getparent().remove(sh._element)
    for rid, rel in list(slide.part.rels.items()):          # drop the old panel picture if nothing uses it
        if rel.reltype.endswith('/image') and rel.target_ref.endswith('image_panel_d.png'):
            slide.part.drop_rel(rid)
    P = Panel(slide)

    # ---------------- left: LOH map, haplotype BAF, segment DNA fractions
    x0, w = 0.66, 1.8
    lx0, lx1 = x0 + LOH[0] * w, x0 + LOH[1] * w
    P.text(lx0 - 0.2, 0.0, lx1 - lx0 + 0.4, 0.24, 'LOH', 14, 'som', bold=True)
    P.pill(x0, 0.27, w, 0.1, C['hp1'], C['hp1e'])
    P.pill(x0, 0.41, lx0 - x0, 0.1, C['hp2'], C['hp2e'])
    P.pill(lx0, 0.41, lx1 - lx0, 0.1, C['white'], C['hp2e'], hatch=True)
    P.pill(lx1, 0.41, x0 + w - lx1, 0.1, C['hp2'], C['hp2e'])

    ty, th = 0.66, 0.84                                  # haplotype BAF track
    P.rect(lx0, ty, lx1 - lx0, th, C['lsom'], None)
    P.line(x0, ty + th / 2, x0 + w, ty + th / 2, C['grid'], 0.75, dash='dash')
    for a, b, v in SEGS:
        P.line(x0 + a * w, ty + (1 - v) * th - 0.015, x0 + b * w, ty + (1 - v) * th - 0.015, C['blue'], 2.5)
        P.line(x0 + a * w, ty + v * th + 0.015, x0 + b * w, ty + v * th + 0.015, C['green'], 2.5)
    P.line(x0, ty, x0, ty + th, C['ink'], 0.9)
    P.text(x0 - 0.2, ty - 0.08, 0.15, 0.16, '1', 12, 'mute', align='r')
    P.text(x0 - 0.2, ty + th - 0.08, 0.15, 0.16, '0', 12, 'mute', align='r')
    P.text(x0 + w + 0.03, ty + 0.02, 0.3, 0.2, 'HP1', 12, 'blue', align='l')
    P.text(x0 + w + 0.03, ty + th - 0.22, 0.3, 0.2, 'HP2', 12, 'dgreen', align='l')
    P.text(-0.24, ty + th / 2 - 0.2, 0.8, 0.4, 'Haplotype\nBAF', 13, rot=270)

    src = FRACTION_PART[mode](P, x0, w, lx0, lx1, ty, th)

    # ---------------- right: bounded search
    gx, gy, gw, gh = 3.03, 0.3, 1.24, 1.45               # grid box, y downwards
    P.text(gx - 0.2, 0.0, gw + 0.4, 0.24, 'Bounded search', 14, bold=True)
    X = lambda p: gx + (p - 0.1) / 0.9 * gw
    Y = lambda s: gy + gh - (s - 1.0) / 4.0 * gh
    psi = np.linspace(1.0, 5.0, 40)
    lo, hi = p_of(psi, F0 - HALF), p_of(psi, F0 + HALF)
    band = [(X(a), Y(s)) for a, s in zip(lo, psi)] + [(X(b), Y(s)) for b, s in zip(hi[::-1], psi[::-1])]
    P.poly(band, fill=C['lsom'], line=C['som'], lw=1.0)
    for p in np.arange(0.14, 1.0, 0.105):
        for s in np.arange(1.25, 5.0, 0.48):
            inside = p_of(s, F0 - HALF) <= p <= p_of(s, F0 + HALF)
            P.dot(X(p), Y(s), 0.045 if inside else 0.035, C['som'] if inside else C['grid'])
    P.line(gx, gy + gh, gx + gw + 0.04, gy + gh, C['ink'], 1.0)
    P.line(gx, gy + gh, gx, gy - 0.04, C['ink'], 1.0)
    P.text(gx, gy + gh + 0.03, gw, 0.22, 'Purity', 13)
    P.text(gx - 0.52, gy + gh / 2 - 0.1, 0.8, 0.2, 'Ploidy', 13, rot=270)
    sx, sy = X(P_STAR), Y(PSI_STAR)
    P.rect(sx - 0.1, sy - 0.1, 0.2, 0.2, C['som'], C['white'], 0.5, shape=MSO_SHAPE.STAR_5_POINT)
    P.text(sx - 0.68, sy - 0.11, 0.55, 0.22, 'best fit', 12, 'som', bold=True, align='r')
    tx, ty2 = X(p_of(1.7, F0)), Y(1.7)
    P.curve(src, (tx - 0.07, ty2), -0.25, C['som'], 1.5)

    # ---------------- copies per haplotype for the best fit
    cx0, cy_base, cw = 3.0, 2.98, 0.315
    P.text(cx0 - 0.15, 2.07, 4 * cw + 0.3, 0.42, 'Major + minor\ncopy number', 13, bold=True)
    bh, bg = 0.09, 0.035
    for i, (c1, c2) in enumerate(CN):
        x = cx0 + i * cw
        if i == LOH_I:
            P.rect(x + 0.01, cy_base - 0.47, cw - 0.02, 0.5, C['lsom'], None)
        k = 0
        for n, fc, ec in ((c1, RGBColor.from_string('A6A6A6'), RGBColor.from_string('7F7F7F')),
                          (c2, RGBColor.from_string('E0E0E0'), RGBColor.from_string('BFBFBF'))):
            for _ in range(n):
                P.pill(x + 0.04, cy_base - (k + 1) * bh - k * bg, cw - 0.08, bh, fc, ec, 0.6)
                k += 1
        P.text(x, cy_base + 0.03, cw, 0.2, f'{c1}+{c2}', 12)
    P.curve((sx + 0.12, sy), (cx0 + 4 * cw + 0.08, 2.24), -0.3, C['som'], 1.25)
    return P


# ---------------------------------------------------------------- how the tumor DNA fraction is shown
def part_swarm(P, x0, w, lx0, lx1, ty, th):
    """Each mark is one segment's implied tumor DNA fraction f_r. The four segments drawn above are linked to
    their marks; light marks are other segments of the genome. Segments with one minor copy share one value,
    LOH segments give the rightmost peak, which centres the search range."""
    base, cw, mw, mh, step = 2.82, 0.16, 0.14, 0.055, 0.072
    rng = np.random.default_rng(2)
    top = {}

    def place(v, fill, line=None):
        col = int(round(v * w / cw))
        k = top.get(col, 0)
        top[col] = k + 1
        cx, cy = x0 + col * cw, base - mh / 2 - 0.012 - k * step
        P.pill(cx - mw / 2, cy - mh / 2, mw, mh, fill, line or fill, 0.75)
        return cx, cy

    wl, wr = x0 + (F0 - HALF) * w, x0 + (F0 + HALF) * w
    P.rect(wl, base - 0.6, wr - wl, 0.6, C['lsom'], None)
    for v in FR[0] + rng.normal(0, 0.004, 7):
        place(v, RGBColor.from_string('E3E3E3'))
    for v in F0 + rng.normal(0, 0.008, 5):
        place(v, RGBColor.from_string('F8CBAD'))
    for i in (2, 1, 0, LOH_I):                           # stack so that the leftmost segment ends on top
        a, b, _ = SEGS[i]
        is_loh = i == LOH_I
        cx, cy = place(FR[i], C['som'] if is_loh else RGBColor.from_string('8C8C8C'))
        mx = x0 + (a + b) / 2 * w
        if is_loh:
            end = (cx, cy - mh / 2 - 0.02)
        else:
            end = (cx - mw / 2 - 0.02, cy) if mx < cx else (cx + mw / 2 + 0.02, cy)
        P.line(mx, ty + th + 0.03, end[0], end[1], C['som'] if is_loh else C['gray'],
               1.25 if is_loh else 1.0, dash=None if is_loh else 'dash', arrow=True)
    P.line(x0, base, x0 + w, base, C['ink'], 0.9)
    P.text(x0 - 0.08, base + 0.02, 0.16, 0.18, '0', 12, 'mute')
    P.text(x0 + w - 0.08, base + 0.02, 0.16, 0.18, '1', 12, 'mute')
    P.text(x0 + 0.1, base + 0.19, w - 0.2, 0.22, 'Implied tumor DNA fraction', 13)
    P.text(wr + 0.04, base - 0.42, 0.6, 0.4, 'LOH\nsegments', 12, 'som', bold=True, align='l')
    return (wr + 0.02, base - 0.58)


def part_share(P, x0, w, lx0, lx1, ty, th):
    """In LOH, the lost haplotype's reads come from normal DNA; that share gives the tumor DNA fraction."""
    v = SEGS[LOH_I][2]
    xb = lx1 + 0.06
    y_h2, y0 = ty + v * th + 0.015, ty + th
    P.line(xb, y_h2, xb, y0, C['mute'], 1.25)
    P.line(xb - 0.05, y_h2, xb, y_h2, C['mute'], 1.25)
    P.line(xb - 0.05, y0, xb, y0, C['mute'], 1.25)
    P.text((lx0 + lx1) / 2 - 0.5, y0 + 0.03, 1.0, 0.2, 'normal DNA', 12, 'mute')
    by, bh = 2.4, 0.3
    P.text(x0, by - 0.3, w, 0.24, 'Tumor DNA fraction', 13, bold=True)
    fx = x0 + F0 * w
    P.rect(x0, by, fx - x0, bh, C['som'], None)
    P.rect(fx, by, x0 + w - fx, bh, C['grid'], None)
    P.text(x0, by + bh + 0.02, fx - x0, 0.2, 'tumor', 12, 'som')
    P.text(fx, by + bh + 0.02, x0 + w - fx, 0.2, 'normal', 12, 'mute')
    P.line((lx0 + lx1) / 2, y0 + 0.25, x0 + w - 0.2, by - 0.32, C['gray'], 1.0, arrow=True)
    return (x0 + w + 0.04, by + bh / 2)


def part_track(P, x0, w, lx0, lx1, ty, th):
    """Implied tumor DNA fraction per segment, on the same genome axis; only the LOH segment is informative."""
    y1, h = 1.78, 0.9
    P.rect(lx0, y1, lx1 - lx0, h, C['lsom'], None)
    vals = [0.38, 0.27, 0.33, F0]
    for (a, b, _), f in zip(SEGS, vals):
        y = y1 + (1 - f) * h
        if f == F0:
            P.line(x0 + a * w, y, x0 + b * w, y, C['som'], 3.0)
        else:
            P.line(x0 + a * w, y, x0 + b * w, y, C['gray'], 2.0, dash='sysDash')
    P.line(x0, y1, x0, y1 + h, C['ink'], 0.9)
    P.text(x0 - 0.2, y1 - 0.08, 0.15, 0.16, '1', 12, 'mute', align='r')
    P.text(x0 - 0.2, y1 + h - 0.08, 0.15, 0.16, '0', 12, 'mute', align='r')
    P.text(-0.24, y1 + h / 2 - 0.2, 0.8, 0.4, 'Tumor DNA\nfraction', 13, rot=270)
    yf = y1 + (1 - F0) * h
    P.line(lx1, yf, x0 + w + 0.25, yf, C['som'], 1.25, dash='dash')
    P.text(lx0 - 0.05, y1 + h + 0.03, lx1 - lx0 + 0.1, 0.2, 'from LOH', 12, 'som', bold=True)
    return (x0 + w + 0.25, yf)


FRACTION_PART = {'swarm': part_swarm, 'share': part_share, 'track': part_track}


if __name__ == '__main__':
    path = sys.argv[1]
    mode = sys.argv[2] if len(sys.argv) > 2 else 'swarm'
    pres = Presentation(path)
    build(pres, mode)
    pres.save(path)
    print('saved', path)
