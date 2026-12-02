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


def _logo_points():
    import re
    nums = [float(v) for v in re.findall(r"-?\d+\.?\d*", NAVY_D)]
    return list(zip(nums[0::2], nums[1::2]))


LOGO_PTS = _logo_points()


def _edge_clearance(x, y, w):
    """Smallest distance from the logo outline to the left and to the
    right half of the hex boundary (logo top-left at x, y)."""
    k = w / LOGO_W
    v = hex_points(R)    ## top, upper-left, lower-left, bottom, ...
    left = [(v[0], v[1]), (v[1], v[2])]
    right = [(v[5], v[0]), (v[4], v[5])]

    def dist(p, a, b):
        (px, py), (ax, ay), (bx, by) = p, a, b
        dx, dy = bx - ax, by - ay
        t = max(0, min(1, ((px - ax) * dx + (py - ay) * dy)
                       / (dx * dx + dy * dy)))
        return math.hypot(px - ax - t * dx, py - ay - t * dy)

    pts = [(x + k * px, y + k * py) for px, py in LOGO_PTS]
    dl = min(dist(p, a, b) for p in pts for a, b in left)
    dr = min(dist(p, a, b) for p in pts for a, b in right)
    return dl, dr


def optical_x(y, w):
    """x offset that centres the logo optically: equal clearance to the
    left and right hex edges instead of a centred bounding box (the
    square U corner otherwise sits closer to the edge than the D's
    curve)."""
    lo, hi = CX - w / 2 - 200, CX - w / 2 + 200
    for _ in range(40):
        mid = (lo + hi) / 2
        dl, dr = _edge_clearance(mid, y, w)
        lo, hi = (lo, mid) if dl > dr else (mid, hi)
    return (lo + hi) / 2


def logo(x, y, w, navy=NAVY, yellow=YELLOW):
    """UniDec logo, top-left at (x, y), width w; x=None centres it
    optically."""
    if x is None:
        x = optical_x(y, w)
    k = w / LOGO_W
    return (f'<g transform="translate({x:.1f},{y:.1f}) scale({k:.4f})">'
            f'<path fill="{navy}" fill-rule="evenodd" d="{NAVY_D}"/>'
            f'<path fill="{yellow}" fill-rule="evenodd" d="{YEL_D}"/>'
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
## Real native MS spectrum (UniDec example data, see bin_spectrum.py)
## --------------------------------------------------------------------
def load_spectrum(path=os.path.join(HERE, "nanodisc-spectrum.csv")):
    mz, inten = [], []
    with open(path) as fh:
        next(fh)
        for line in fh:
            m, v = line.split(",")
            mz.append(float(m))
            inten.append(float(v))
    return mz, inten


MZ, INT = load_spectrum()


def spectrum_path(xs, ys, x0, x1, base, height):
    lo, hi = xs[0], xs[-1]
    pts = [(x0 + (x - lo) / (hi - lo) * (x1 - x0), base - y * height)
           for x, y in zip(xs, ys)]
    return "M" + "L".join(f"{x:.1f},{y:.1f}" for x, y in pts)


GAP = 26  ## gap between ground and border band


def ground(colour, base=1600, height=340):
    """The spectrum as a landscape filled down towards the bottom of
    the hex in the border colour, inset by a thin gap so the border
    band (with the URL) stays visible as its own frame."""
    r_in = (R * math.cos(math.radians(30)) - BORDER - GAP) \
        / math.cos(math.radians(30))
    d = spectrum_path(MZ, INT, -20, W + 20, base, height)
    return (f'<clipPath id="inner"><path d="{poly(hex_points(r_in))}"/>'
            f'</clipPath><path clip-path="url(#inner)" '
            f'd="{d}L{W + 20},{H + 20}L-20,{H + 20}Z" fill="{colour}"/>')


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
    """URL set inside the border band along the lower-right edge."""
    d, _ = text_path(txt, FONT_SEMI, size, 0, 0, anchor="middle")
    asc, desc = 0.74 * size, 0.24 * size
    ## centre the glyph box (ascender to descender) in the band
    mid = R * math.cos(math.radians(30)) - band / 2
    r = mid + (asc - desc) / 2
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
    b.append(name("unidec", "r", 320, 640, NAVY, R_BLUE))
    lw = 600
    b.append(logo(None, 765, lw))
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
    lw = 780
    b.append(logo(None, 330, lw, navy="#ffffff", yellow=YELLOW))
    b.append(name("unidec", "r", 290, 1150, "#ffffff", YELLOW))
    b.append(border(YELLOW))
    b.append(url_low("www.bioconductor.org", NAVY))
    return svg("\n".join(b), "unidecr")


## --------------------------------------------------------------------
## Variant C: minimal, logo-first, light
## --------------------------------------------------------------------
def variant_c():
    b = [CLIP, f'<path d="{poly(hex_points(R))}" fill="#ffffff"/>',
         '<g clip-path="url(#hexclip)">', ground(NAVY), '</g>']
    lw = 780
    b.append(logo(None, 330, lw))
    b.append(name("unidecr", None, 290, 1150, NAVY, None))
    b.append(border(NAVY))
    b.append(url_low("www.bioconductor.org", YELLOW))
    return svg("\n".join(b), "unidecr")


if __name__ == "__main__":
    out = sys.argv[1]
    for k, f in {"a": variant_a, "b": variant_b, "c": variant_c}.items():
        open(f"{out}/logo-{k}.svg", "w").write(f())
