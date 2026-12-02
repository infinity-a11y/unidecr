"""Generate unidecr hex sticker variants as SVG.

Usage: python3 make_logos.py OUTDIR

Coordinate system: pointy-top hexagon, viewBox 0 0 1732 2000
(width/height 181 x 209 px, the usual hexSticker aspect ratio 0.866).
Text is converted to outlines so the SVG renders identically
everywhere without the font installed.
"""
import math
import os
import sys
from fontTools.ttLib import TTFont
from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.pens.transformPen import TransformPen

W, H = 1732, 2000
CX, CY, R = 866, 1000, 1000
HERE = os.path.dirname(os.path.abspath(__file__))
## Poppins (SIL Open Font License 1.1), not committed; download from
## https://github.com/google/fonts/tree/main/ofl/poppins
FONT_DIR = os.environ.get("POPPINS_DIR", os.path.join(HERE, "fonts"))
FONT_BOLD = os.path.join(FONT_DIR, "Poppins-Bold.ttf")
FONT_SEMI = os.path.join(FONT_DIR, "Poppins-SemiBold.ttf")
LOGO_W, LOGO_H = 583, 399
NAVY_D = open(os.path.join(HERE, "unidec-logo-navy.d")).read()
YEL_D = open(os.path.join(HERE, "unidec-logo-yellow.d")).read()

NAVY = "#272452"
YELLOW = "#F5D048"
R_BLUE = "#276DC3"       # R logo blue
GREY = "#95959c"         # RforMassSpectrometry sticker border grey
TEXT = "#2e3131"         # RforMassSpectrometry sticker text colour


def hex_points(r, cx=CX, cy=CY):
    pts = []
    for k in range(6):
        a = math.radians(90 + 60 * k)
        pts.append((cx + r * math.cos(a), cy - r * math.sin(a)))
    return pts


def poly(pts):
    return "M" + "L".join(f"{x:.1f},{y:.1f}" for x, y in pts) + "Z"


def polar(r, deg):
    a = math.radians(deg)
    return (CX + r * math.cos(a), CY - r * math.sin(a))


def text_path(txt, font_file, size, x, y, anchor="middle",
              letter_spacing=0.0):
    """Return (path d, width) for txt with baseline at y."""
    f = TTFont(font_file)
    gs = f.getGlyphSet()
    cmap = f.getBestCmap()
    upm = f["head"].unitsPerEm
    s = size / upm
    names = [cmap[ord(c)] for c in txt]
    adv = [gs[n].width * s for n in names]
    total = sum(adv) + letter_spacing * (len(names) - 1)
    if anchor == "middle":
        x0 = x - total / 2
    elif anchor == "end":
        x0 = x - total
    else:
        x0 = x
    pen = SVGPathPen(gs)
    cur = x0
    for n, a in zip(names, adv):
        tp = TransformPen(pen, (s, 0, 0, -s, cur, y))
        gs[n].draw(tp)
        cur += a + letter_spacing
    return pen.getCommands(), total


def logo(x, y, w, navy=NAVY, yellow=YELLOW):
    """UniDec logo, top-left at (x, y), width w."""
    k = w / LOGO_W
    return (f'<g transform="translate({x:.1f},{y:.1f}) scale({k:.4f})">'
            ## yellow first, grown by a stroke, so the navy shape (which
            ## has a D-shaped hole) overlaps it: no anti-aliasing seam
            f'<path fill="{yellow}" stroke="{yellow}" stroke-width="5" '
            f'stroke-linejoin="round" fill-rule="evenodd" d="{YEL_D}"/>'
            f'<path fill="{navy}" fill-rule="evenodd" d="{NAVY_D}"/>'
            f'</g>')


def svg(body, title):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" '
            f'viewBox="0 0 {W} {H}" width="181" height="209">\n'
            f'<title>{title}</title>\n{body}\n</svg>\n')


BORDER = 86
CLIP = (f'<defs><clipPath id="hexclip"><path d="{poly(hex_points(R - 2))}"/>'
        f'</clipPath></defs>')


def border(colour, width=BORDER):
    return (f'<path d="{poly(hex_points(R - width / 2))}" fill="none" '
            f'stroke="{colour}" stroke-width="{width}" '
            f'stroke-linejoin="round"/>')


## --------------------------------------------------------------------
## Stylised native MS spectrum
## --------------------------------------------------------------------
def native_ms(nbins=1100, oversample=12, seed=11):
    """Stylised raw native MS spectrum, built from the features experts
    recognise (compare membrane-protein or nanodisc spectra):

    - a broad, noisy raised baseline ("hump") of unresolved species
      that rises gently from a flat baseline and decays slowly;
    - a dense forest of narrow peaks from overlapping charge-state
      series, each under its own envelope, with ragged heights;
    - a few tall needle peaks standing out of the forest;
    - a sparse tail of small peaks towards high m/z.

    Sampled finely and reduced with a per-bin maximum so the needles
    survive. Returns lists (x in 0..1, intensity with max 1).
    """
    import random
    rng = random.Random(seed)
    n = nbins * oversample
    xs = [i / (n - 1) for i in range(n)]
    y = [0.0] * n

    def add_peak(c, h, sd):
        lo = max(0, int((c - 5 * sd) * (n - 1)))
        hi = min(n, int((c + 5 * sd) * (n - 1)) + 2)
        for i in range(lo, hi):
            y[i] += h * math.exp(-0.5 * ((xs[i] - c) / sd) ** 2)

    ## raised baseline hump: steep rise, slow decay, ragged
    for i, x in enumerate(xs):
        rise = 1 / (1 + math.exp(-(x - 0.22) / 0.055))
        decay = math.exp(-max(0.0, x - 0.40) / 0.30)
        dip = 1 - 0.55 * math.exp(-0.5 * ((x - 0.47) / 0.012) ** 2)
        y[i] += 0.13 * rise * decay * dip
    ## charge-state series: (start, spacing growth, envelope centre,
    ## envelope sd, height)
    series = [(0.10, 0.0105, 0.33, 0.13, 0.42),
              (0.16, 0.0145, 0.58, 0.14, 0.46),
              (0.30, 0.0230, 0.70, 0.12, 0.30)]
    for start, step, ec, esd, h in series:
        c = start
        while c < 1.0:
            env = math.exp(-0.5 * ((c - ec) / esd) ** 2)
            add_peak(c, h * env * rng.uniform(0.55, 1.2), 0.0013)
            ## adduct shoulder
            add_peak(c + 0.0028, 0.35 * h * env, 0.0016)
            c += step * (1 + 0.6 * c)        ## spacing grows with m/z
    ## grass: many small unresolved peaks on the hump
    for _ in range(420):
        c = rng.uniform(0.06, 0.98)
        env = (1 / (1 + math.exp(-(c - 0.2) / 0.06))
               * math.exp(-max(0.0, c - 0.4) / 0.35))
        add_peak(c, rng.uniform(0.02, 0.11) * env, 0.0009)
    ## tall needles
    for c, h in [(0.14, 0.62), (0.20, 0.72), (0.25, 0.78), (0.36, 0.55),
                 (0.48, 1.0), (0.62, 0.70), (0.66, 0.62), (0.73, 0.48),
                 (0.85, 0.30)]:
        add_peak(c, h, 0.0011)
    ## per-bin maximum
    out_x, out_y = [], []
    for b in range(nbins):
        seg = y[b * oversample:(b + 1) * oversample]
        out_x.append((b + 0.5) / nbins)
        out_y.append(max(seg))
    top = max(out_y)
    return out_x, [v / top for v in out_y]


MZ, INT = native_ms()


def spectrum_path(xs, ys, x0, x1, base, height):
    lo, hi = xs[0], xs[-1]
    pts = [(x0 + (x - lo) / (hi - lo) * (x1 - x0), base - y * height)
           for x, y in zip(xs, ys)]
    return "M" + "L".join(f"{x:.1f},{y:.1f}" for x, y in pts)


GAP = 26  ## gap between ground and border band


def ground(colour, base=1590, height=380):
    """The spectrum as a landscape filled down towards the bottom of
    the hex in the border colour, inset by a thin gap so the border
    band (with the URL) stays visible as its own frame."""
    r_in = (R * math.cos(math.radians(30)) - BORDER - GAP) \
        / math.cos(math.radians(30))
    d = spectrum_path(MZ, INT, 280, 1470, base, height)
    return (f'<clipPath id="inner"><path d="{poly(hex_points(r_in))}"/>'
            f'</clipPath><path clip-path="url(#inner)" '
            f'd="M-20,{base}L{d[1:]}L{W + 20},{base}'
            f'L{W + 20},{H + 20}L-20,{H + 20}Z" fill="{colour}"/>')


def name(txt, rtxt, size, y, col, rcol):
    """Package name centred at baseline y; rtxt drawn in rcol."""
    d1, w1 = text_path(txt, FONT_BOLD, size, 0, 0, anchor="start")
    if not rtxt:
        return (f'<g transform="translate({CX - w1 / 2:.1f},{y})">'
                f'<path fill="{col}" d="{d1}"/></g>')
    d2, w2 = text_path(rtxt, FONT_BOLD, size, 0, 0, anchor="start")
    x0 = CX - (w1 + w2) / 2
    return (f'<g transform="translate({x0:.1f},{y})">'
            f'<path fill="{col}" d="{d1}"/>'
            f'<path fill="{rcol}" transform="translate({w1:.1f},0)" '
            f'd="{d2}"/></g>')


def url_low(txt, colour, size=46, band=BORDER):
    """URL set inside the border band along the lower-right edge,
    its ink (actual glyph bounds) centred across the band."""
    from fontTools.pens.boundsPen import BoundsPen
    d, _ = text_path(txt, FONT_SEMI, size, 0, 0, anchor="middle")
    f = TTFont(FONT_SEMI)
    gs, cmap = f.getGlyphSet(), f.getBestCmap()
    s = size / f["head"].unitsPerEm
    lo, hi = 0.0, 0.0
    for ch in set(txt):
        bp = BoundsPen(gs)
        gs[cmap[ord(ch)]].draw(bp)
        if bp.bounds:
            lo, hi = min(lo, bp.bounds[1] * s), max(hi, bp.bounds[3] * s)
    ## band centre, measured from the hex centre along the edge normal
    mid = R * math.cos(math.radians(30)) - band / 2
    r = mid + (hi + lo) / 2   ## baseline offset so the ink is centred
    mx, my = polar(r, -60)
    return (f'<g transform="translate({mx:.1f},{my:.1f}) rotate(-30)">'
            f'<path fill="{colour}" d="{d}"/></g>')


## --------------------------------------------------------------------
## Variant A: RforMassSpectrometry family look
## --------------------------------------------------------------------
def variant_a():
    b = [CLIP, f'<path d="{poly(hex_points(R))}" fill="#ffffff"/>',
         '<g clip-path="url(#hexclip)">']
    ## light beams as in the Spectra / MsCoreUtils stickers
    b.append(f'<path d="{poly([(CX, CY), polar(R, 150), polar(R, 210)])}" '
             f'fill="#246abe" fill-opacity="0.38"/>')
    v30, v90 = polar(R, 30), polar(R, 90)
    p1 = (v30[0] + (v90[0] - v30[0]) / 3, v30[1] + (v90[1] - v30[1]) / 3)
    p2 = (v30[0] + 2 * (v90[0] - v30[0]) / 3,
          v30[1] + 2 * (v90[1] - v30[1]) / 3)
    for (a, c), col in zip([(v30, p1), (p1, p2), (p2, v90)],
                           ["#fef14e", "#f4810b", "#9200fc"]):
        b.append(f'<path d="{poly([(CX, CY), a, c])}" fill="{col}" '
                 f'fill-opacity="0.25"/>')
    b.append(ground(GREY))
    b.append('</g>')
    b.append(name("unidec", "r", 300, 730, NAVY, R_BLUE))
    lw = 600
    b.append(logo(CX - lw / 2, 840, lw))
    b.append(border(GREY))
    b.append(url_low("www.bioconductor.org", "#ffffff"))
    return svg("\n".join(b), "unidecr")


## --------------------------------------------------------------------
## Variant B: UniDec brand colours, dark hex
## --------------------------------------------------------------------
def variant_b():
    b = [CLIP, f'<path d="{poly(hex_points(R))}" fill="{NAVY}"/>',
         '<g clip-path="url(#hexclip)">', ground(YELLOW), '</g>']
    ## logo with the U knocked out in white so it reads on navy
    lw = 740
    b.append(logo(CX - lw / 2, 420, lw, navy="#ffffff", yellow=YELLOW))
    b.append(name("unidec", "r", 280, 1250, "#ffffff", YELLOW))
    b.append(border(YELLOW))
    b.append(url_low("www.bioconductor.org", NAVY))
    return svg("\n".join(b), "unidecr")


## --------------------------------------------------------------------
## Variant C: minimal, logo-first, light
## --------------------------------------------------------------------
def variant_c():
    b = [CLIP, f'<path d="{poly(hex_points(R))}" fill="#ffffff"/>',
         '<g clip-path="url(#hexclip)">', ground(NAVY), '</g>']
    lw = 740
    b.append(logo(CX - lw / 2, 420, lw))
    b.append(name("unidecr", None, 280, 1250, NAVY, None))
    b.append(border(NAVY))
    b.append(url_low("www.bioconductor.org", YELLOW))
    return svg("\n".join(b), "unidecr")


## --------------------------------------------------------------------
## Variant D: spectrum silhouette as full-hex background
## --------------------------------------------------------------------
def variant_d():
    ## spectrum spans the hex: baseline near the bottom vertex, tallest
    ## needle reaching close to the top
    spec = spectrum_path(MZ, INT, -60, W + 60, 1880, 1620)
    b = [CLIP, f'<path d="{poly(hex_points(R))}" fill="{NAVY}"/>',
         '<g clip-path="url(#hexclip)">',
         f'<path d="M-60,1880L{spec[1:]}L{W + 60},1880L{W + 60},{H + 20}'
         f'L-60,{H + 20}Z" fill="#4a4785"/>',
         '</g>']
    lw = 740
    b.append(logo(CX - lw / 2, 420, lw, navy="#ffffff", yellow=YELLOW))
    b.append(name("unidec", "r", 280, 1250, "#ffffff", YELLOW))
    b.append(border(YELLOW))
    b.append(url_low("www.bioconductor.org", NAVY))
    return svg("\n".join(b), "unidecr")


if __name__ == "__main__":
    out = sys.argv[1]
    for k, f in {"a": variant_a, "b": variant_b, "c": variant_c,
                 "d": variant_d}.items():
        open(f"{out}/logo-{k}.svg", "w").write(f())
