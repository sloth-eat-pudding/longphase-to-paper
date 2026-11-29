"""Figure 1(d) drafts in the Figure 1 visual style (Calibri, haplotype bars, pastel HP1/HP2 colors).

Each option is drawn at the size of the panel-d picture in Figure_1.pptx (4.35 x 3.28 in) and pasted into a
render of Figure_1.pdf to show it in context. Illustrative only.
"""
import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Ellipse, Rectangle
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
FONTDIR = '/Applications/Microsoft PowerPoint.app/Contents/Resources/DFonts/'
for f in ('Calibri.ttf', 'Calibrib.ttf', 'Calibrii.ttf'):
    font_manager.fontManager.addfont(FONTDIR + f)
plt.rcParams.update({'font.family': 'Calibri', 'mathtext.fontset': 'custom', 'mathtext.rm': 'Calibri',
                     'mathtext.it': 'Calibri:italic', 'mathtext.bf': 'Calibri:bold'})

W, H = 3977639 / 914400, 2999232 / 914400          # panel picture size on the slide (in)
HP1, HP2 = '#BDD7EE', '#C5E0B4'
DARK, BLUE, SOM, GRAY, TXT, MUTE = '#2F5597', '#2E75B6', '#C55A11', '#C9C9C9', '#262626', '#7F7F7F'
LSOM, LBLU, LGRN = '#FBE5D6', '#DEEBF7', '#E2F0D9'


def canvas():
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.axis('off')
    return fig, ax


def rbox(ax, x, y, w, h, fc, ec, lw=1.0, r=0.06, z=2, hatch=None):
    p = FancyBboxPatch((x, y), w, h, boxstyle=f'round,pad=0,rounding_size={r}', fc=fc, ec=ec, lw=lw,
                       zorder=z, hatch=hatch)
    ax.add_patch(p)
    return p


def arr(ax, x0, y0, x1, y1, c='#A6A6A6', lw=1.6, ms=11, cs='arc3', z=4):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='-|>', mutation_scale=ms, color=c, lw=lw,
                                 connectionstyle=cs, zorder=z, shrinkA=0, shrinkB=0))


def chrom(ax, x0, x1, split, y, h=0.13, gap=0.05, labels=True, fs=12.5):
    """HP1/HP2 bars as in panels b and c; HP2 hatched (lost) in the LOH part."""
    if labels:
        ax.plot([x0, x1], [y + 2 * h + gap + 0.07] * 2, color=TXT, lw=0.9)
        ax.plot([split, split], [y + 2 * h + gap + 0.03, y + 2 * h + gap + 0.13], color=TXT, lw=0.9)
        ax.text((x0 + split) / 2, y + 2 * h + gap + 0.11, 'Non-LOH', ha='center', va='bottom', fontsize=fs,
                color=TXT)
        ax.text((split + x1) / 2, y + 2 * h + gap + 0.11, 'LOH', ha='center', va='bottom', fontsize=fs,
                color=TXT)
    rbox(ax, x0, y + h + gap, x1 - x0, h, HP1, '#9DC3E6', lw=0.8, r=h / 2)
    rbox(ax, x0, y, split - x0, h, HP2, '#A9D18E', lw=0.8, r=h / 2)
    plt.rcParams['hatch.color'] = '#A9D18E'
    plt.rcParams['hatch.linewidth'] = 0.6
    rbox(ax, split, y, x1 - split, h, 'white', '#A9D18E', lw=0.8, r=h / 2, hatch='//////')


def chips(ax, x, y, w, h, gap, vertical=False, fs=11.5, names=None):
    names = names or ['Tumor DNA\nfraction $f$', r'Ploidy $\psi$', 'Allele-specific\ncopy number']
    cols = [(LSOM, SOM), (LBLU, DARK), (LGRN, '#70AD47')]
    for i, (t, (fc, ec)) in enumerate(zip(names, cols)):
        xx, yy = (x, y - i * (h + gap)) if vertical else (x + i * (w + gap), y)
        rbox(ax, xx, yy, w, h, fc, ec, lw=1.1, r=0.07)
        ax.text(xx + w / 2, yy + h / 2, t, ha='center', va='center', fontsize=fs, color=TXT, linespacing=0.95)


def reads(ax, x0, x1, y, hp, n, rng, dy=0.075, hgt=0.05):
    """A stack of n reads of one haplotype between x0 and x1."""
    col = HP1 if hp == 1 else HP2
    for i in range(n):
        a = x0 + rng.uniform(0, 0.25)
        b = x1 - rng.uniform(0, 0.25)
        ax.add_patch(Rectangle((a, y - i * dy), b - a, hgt, fc=col, ec='none', zorder=2))
    return y - (n - 1) * dy


def blob(ax, x, y, peak, sx=0.22, sy=0.2):
    for k, a in enumerate(np.linspace(1, 0.25, 6)):
        ax.add_patch(Ellipse((x, y), 2 * sx * a, 2 * sy * a, fc=plt.cm.Blues(0.25 + 0.6 * peak * (1 - a)),
                             ec='none', zorder=2, alpha=0.9))


def save(fig, name):
    p = os.path.join(HERE, name)
    fig.savefig(p, dpi=600, transparent=False, facecolor='white')
    plt.close(fig)
    return p


# ------------------------------------------------------------------ option 1: reads in LOH
def option1():
    rng = np.random.default_rng(1)
    fig, ax = canvas()
    x0, x1, sp = 0.45, 4.15, 2.45
    chrom(ax, x0, x1, sp, 2.42)
    # read stacks: Non-LOH balanced, LOH mostly HP1 with a few HP2 reads (normal DNA)
    yb = reads(ax, x0 + 0.05, sp - 0.08, 2.22, 1, 4, rng)
    reads(ax, x0 + 0.05, sp - 0.08, yb - 0.085, 2, 4, rng)
    yb = reads(ax, sp + 0.08, x1 - 0.3, 2.22, 1, 6, rng)
    yl = reads(ax, sp + 0.08, x1 - 0.3, yb - 0.085, 2, 2, rng)
    ax.text(sp + 0.12, yl - 0.13, 'HP2 reads = normal DNA', fontsize=11, color=MUTE, va='top')
    # f0 bracket
    ax.plot([x1 - 0.24, x1 - 0.2, x1 - 0.2, x1 - 0.24], [2.27, 2.27, yl, yl], color=SOM, lw=1.2)
    ax.text(x1 - 0.16, (2.27 + yl) / 2, '$f_0$', fontsize=14, color=SOM, ha='left', va='center',
            fontweight='bold')
    # fit steps
    ys = 0.86
    rbox(ax, 0.45, ys, 1.75, 0.42, 'white', '#A6A6A6', lw=1.0)
    ax.text(1.325, ys + 0.21, 'Purity-ploidy fit\nwithin $f_0 \\pm 0.05$', ha='center', va='center',
            fontsize=11.5, color=TXT, linespacing=0.95)
    arr(ax, 2.24, ys + 0.21, 2.44, ys + 0.21)
    rbox(ax, 2.48, ys, 1.67, 0.42, 'white', '#A6A6A6', lw=1.0)
    ax.text(3.315, ys + 0.21, r'2$\times$ ploidy check' + '\n(integer copy number)', ha='center',
            va='center', fontsize=11.5, color=TXT, linespacing=0.95)
    chips(ax, 0.45, 0.14, 1.17, 0.48, 0.095, fs=11)
    ax.text(4.15, 0.68, '$f$ > 0.9: re-phase (c)', fontsize=10.5, color=SOM, ha='right', style='italic')
    return save(fig, 'fig1d_small_1.png')


# ------------------------------------------------------------------ option 2: constrained fit landscape
def option2():
    fig, ax = canvas()
    ox, oy, aw, ah = 0.75, 0.55, 2.1, 2.05
    ax.annotate('', xy=(ox + aw, oy), xytext=(ox, oy), arrowprops=dict(arrowstyle='-|>', color=TXT, lw=1.0))
    ax.annotate('', xy=(ox, oy + ah), xytext=(ox, oy), arrowprops=dict(arrowstyle='-|>', color=TXT, lw=1.0))
    ax.text(ox + aw / 2, oy - 0.08, 'Tumor DNA fraction $f$', ha='center', va='top', fontsize=12.5, color=TXT)
    ax.text(ox - 0.1, oy + ah / 2, r'Ploidy $\psi$', ha='right', va='center', rotation=90, fontsize=12.5,
            color=TXT)
    fx = ox + 1.6
    ax.add_patch(Rectangle((fx - 0.2, oy + 0.02), 0.4, ah - 0.12, fc=LSOM, ec='none', zorder=1))
    for xx in (fx - 0.2, fx + 0.2):
        ax.plot([xx, xx], [oy + 0.02, oy + ah - 0.1], color=SOM, lw=0.9, zorder=1)
    ax.text(fx, oy + ah - 0.05, '$f_0$ from LOH', ha='center', va='bottom', fontsize=12, color=SOM,
            fontweight='bold')
    blob(ax, ox + 0.55, oy + 0.55, 1.0)
    blob(ax, fx, oy + 0.55, 0.9, sx=0.18)
    blob(ax, fx, oy + 1.45, 0.85, sx=0.18)
    ax.plot(ox + 0.55, oy + 0.55, marker='x', ms=9, mew=2, color='#7F7F7F', zorder=5)
    ax.plot(fx, oy + 0.55, marker='o', ms=7, mfc='white', mec=DARK, mew=1.6, zorder=5)
    ax.plot(fx, oy + 1.45, marker='*', ms=14, color=SOM, mec='white', mew=0.6, zorder=5)
    ax.text(fx + 0.24, oy + 0.55, r'$\psi$', fontsize=13, color=DARK, va='center')
    ax.text(fx + 0.24, oy + 1.45, r'$2\psi$', fontsize=13, color=SOM, va='center')
    arr(ax, fx - 0.24, oy + 0.62, fx - 0.24, oy + 1.36, c=SOM, lw=1.3, ms=9, cs='arc3,rad=-0.45')
    ax.text(fx - 0.5, oy + 1.0, r'2$\times$' + '\ncheck', fontsize=11, color=SOM, ha='right', va='center',
            linespacing=0.95)
    chips(ax, 3.1, 2.2, 1.08, 0.5, 0.13, vertical=True, fs=11)
    ax.text(3.64, 0.48, '$f$ > 0.9:\nre-phase (c)', fontsize=10.5, color=SOM, ha='center', va='center',
            style='italic', linespacing=0.95)
    return save(fig, 'fig1d_small_2.png')


# ------------------------------------------------------------------ option 3: phased depth track + integer copy number
def option3():
    fig, ax = canvas()
    x0, x1, sp = 0.45, 4.15, 2.75
    chrom(ax, x0, x1, sp, 2.45)
    # phased depth: HP1 (blue) and HP2 (green) step lines
    base, sc = 1.5, 0.36
    segs = [(x0, 1.55, 1.0, 1.0), (1.55, sp, 2.0, 1.0), (sp, x1, 1.55, 0.3)]
    for a, b, h1, h2 in segs:
        ax.plot([a, b], [base + sc * h1 + 0.035, base + sc * h1 + 0.035], color=BLUE, lw=2.6,
                solid_capstyle='butt')
        ax.plot([a, b], [base + sc * h2 - 0.035, base + sc * h2 - 0.035], color='#70AD47', lw=2.6,
                solid_capstyle='butt')
    ax.text(x0 - 0.06, base + sc * 1.0, 'HP1', fontsize=10.5, color=BLUE, ha='right', va='bottom')
    ax.text(x0 - 0.06, base + sc * 1.0, 'HP2', fontsize=10.5, color='#5A8F38', ha='right', va='top')
    ax.text((sp + x1) / 2, base + sc * 0.3 - 0.07, 'HP2 = normal DNA', fontsize=11, color=MUTE, ha='center',
            va='top')
    # f0 bracket between HP1 and HP2 in LOH
    xb = x1 - 0.12
    ax.annotate('', xy=(xb, base + sc * 0.3), xytext=(xb, base + sc * 1.55),
                arrowprops=dict(arrowstyle='<->', color=SOM, lw=1.2, shrinkA=1, shrinkB=1))
    ax.text(xb - 0.07, base + sc * 0.95, '$f_0$', fontsize=14, color=SOM, ha='right', va='center',
            fontweight='bold')
    # integer copy-number ladder
    lx, ly, lw_ = 0.6, 0.46, 1.65
    ax.text(lx + lw_ / 2, 0.98, r'2$\times$ ploidy check', fontsize=11.5, color=TXT, ha='center')
    for k in range(5):
        xx = lx + k * lw_ / 4
        ax.plot([xx, xx], [ly - 0.12, ly + 0.36], color='#D9D9D9', lw=0.8, zorder=1)
        ax.text(xx, ly - 0.15, str(k), fontsize=10, color=MUTE, ha='center', va='top')
    half = np.array([0.5, 1.0, 1.5, 1.5, 2.0])
    ax.scatter(lx + half * lw_ / 4, np.full(5, ly + 0.26), s=22, color='#A6A6A6', zorder=3)
    ax.scatter(lx + np.clip(2 * half, 0, 4) * lw_ / 4, np.full(5, ly + 0.02), s=22, color=SOM, zorder=3)
    ax.text(lx - 0.07, ly + 0.26, r'$\psi$', fontsize=11.5, color=MUTE, ha='right', va='center')
    ax.text(lx - 0.07, ly + 0.02, r'$2\psi$', fontsize=11.5, color=SOM, ha='right', va='center')
    arr(ax, 2.4, 0.62, 2.6, 0.62)
    chips(ax, 2.68, 0.98, 1.47, 0.36, 0.06, vertical=True, fs=10.5,
          names=['Tumor DNA fraction $f$', r'Ploidy $\psi$', 'Allele-specific CN'])
    return save(fig, 'fig1d_small_3.png')


# ------------------------------------------------------------------ paste into Figure 1 render
def in_context(panel_png, base_png, out_png):
    base = Image.open(base_png).convert('RGB')
    s = base.width / 12239625
    x, y = round(7836408 * s), round(3474720 * s)
    w, h = round(3977639 * s), round(2999232 * s)
    pan = Image.open(panel_png).convert('RGB').resize((w, h), Image.LANCZOS)
    orig = base.copy()
    base.paste(pan, (x, y))
    a = np.asarray(orig.convert('L')).astype(int)
    row = a[y - 6, x:x + w]
    cols = np.where(np.abs(row - 242) <= 4)[0]
    t0, t1 = x + cols.min() - 6, x + cols.max() + 8
    cx = (t0 + t1) // 2
    r = y
    while (a[r, t0:t1] < 235).sum() > 0.5 * (t1 - t0):   # rows still inside the tab
        r += 1
    base.paste(orig.crop((t0, y, t1, r)), (t0, y))
    # panel letter "d": copy only its dark pixels
    bx, by = round(0.07 * w), round(0.06 * h)
    reg = np.asarray(orig.crop((x, y, x + bx, y + by)))
    cur = np.asarray(base.crop((x, y, x + bx, y + by))).copy()
    m = reg.mean(axis=2) < 120
    cur[m] = reg[m]
    base.paste(Image.fromarray(cur), (x, y))
    top = base.crop((round(base.width * 0.26), 0, base.width, round(base.height * 0.53)))
    top.save(out_png)
    return out_png


if __name__ == '__main__':
    base = sys.argv[1]
    for i, fn in enumerate((option1, option2, option3), 1):
        p = fn()
        print(in_context(p, base, os.path.join(HERE, f'fig1d_small_{i}_context.png')))
