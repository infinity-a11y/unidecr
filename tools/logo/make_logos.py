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
            f'<path fill="{navy}" fill-rule="evenodd" d="{NAVY_D}"/>'
            f'<path fill="{yellow}" fill-rule="evenodd" d="{YEL_D}"/>'
            f'</g>')


def gaussian_trace(x0, x1, base, peaks, sigma, npts=600):
    """Polyline d of a sum of Gaussians; peaks = [(x, height)]."""
    pts = []
    for i in range(npts + 1):
        x = x0 + (x1 - x0) * i / npts
        yv = sum(h * math.exp(-0.5 * ((x - px) / sigma) ** 2)
                 for px, h in peaks)
        pts.append((x, base - yv))
    return "M" + "L".join(f"{x:.1f},{y:.1f}" for x, y in pts)


def charge_series(x0, x1, hmax, mass=50000.0, zs=range(12, 23)):
    """Charge-state ladder of one protein mapped to [x0, x1] in m/z."""
    mz = {z: (mass + z * 1.00728) / z for z in zs}
    lo, hi = min(mz.values()), max(mz.values())
    zc = (min(zs) + max(zs)) / 2
    sd = (max(zs) - min(zs)) / 4
    out = []
    for z, m in mz.items():
        x = x0 + (m - lo) / (hi - lo) * (x1 - x0)
        out.append((x, hmax * math.exp(-0.5 * ((z - zc) / sd) ** 2)))
    return out


def url(txt, colour, size=62):
    """URL along the lower-right edge, the hexSticker convention."""
    ## lower-right edge runs from vertex at -30 deg to vertex at -90 deg
    d, _ = text_path(txt, FONT_SEMI, size, 0, 0, anchor="middle")
    mx, my = polar(R * 0.775, -60)
    return (f'<g transform="translate({mx:.1f},{my:.1f}) rotate(-30)">'
            f'<path fill="{colour}" d="{d}"/></g>')


def svg(body, title):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" '
            f'viewBox="0 0 {W} {H}" width="181" height="209">\n'
            f'<title>{title}</title>\n{body}\n</svg>\n')


BORDER = 70
CLIP = (f'<defs><clipPath id="hexclip"><path d="{poly(hex_points(R - 2))}"/>'
        f'</clipPath></defs>')


def border(colour, width=BORDER):
    return (f'<path d="{poly(hex_points(R - width / 2))}" fill="none" '
            f'stroke="{colour}" stroke-width="{width}" '
            f'stroke-linejoin="round"/>')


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
    b.append('</g>')
    ## name
    d1, w1 = text_path("unidec", FONT_BOLD, 330, 0, 0, anchor="start")
    d2, w2 = text_path("r", FONT_BOLD, 330, 0, 0, anchor="start")
    x0 = CX - (w1 + w2) / 2
    b.append(f'<g transform="translate({x0:.1f},700)">'
             f'<path fill="{NAVY}" d="{d1}"/>'
             f'<path fill="{R_BLUE}" transform="translate({w1:.1f},0)" '
             f'd="{d2}"/></g>')
    ## charge-state ladder collapsing to one mass peak
    base = 1080
    pk = charge_series(300, 1080, 230)
    b.append(f'<path d="{gaussian_trace(260, 1120, base, pk, 9)}" '
             f'fill="none" stroke="{GREY}" stroke-width="12" '
             f'stroke-linejoin="round"/>')
    b.append(f'<path d="M1150,{base - 120}l90,0m-30,-30l30,30l-30,30" '
             f'fill="none" stroke="{GREY}" stroke-width="14" '
             f'stroke-linecap="round" stroke-linejoin="round"/>')
    b.append(f'<path d="{gaussian_trace(1260, 1480, base, [(1370, 290)], 16)}"'
             f' fill="none" stroke="{YELLOW}" stroke-width="16" '
             f'stroke-linejoin="round"/>')
    b.append(f'<path d="M250,{base}L1490,{base}" stroke="{GREY}" '
             f'stroke-width="8"/>')
    ## UniDec logo
    lw = 640
    b.append(logo(CX - lw / 2, 1150, lw))
    b.append(border(GREY, 60))
    b.append(url("www.bioconductor.org", TEXT, 58))
    return svg("\n".join(b), "unidecr")


## --------------------------------------------------------------------
## Variant B: UniDec brand colours, dark hex
## --------------------------------------------------------------------
def variant_b():
    b = [CLIP, f'<path d="{poly(hex_points(R))}" fill="{NAVY}"/>',
         '<g clip-path="url(#hexclip)">']
    ## faint charge-state ladder in the background
    base = 1800
    pk = charge_series(120, 1610, 300, zs=range(10, 25))
    b.append(f'<path d="{gaussian_trace(0, W, base, pk, 10)}L{W},{H}L0,{H}Z"'
             f' fill="#ffffff" fill-opacity="0.10"/>')
    b.append('</g>')
    ## logo with the U knocked out in white so it reads on navy
    lw = 980
    b.append(logo(CX - lw / 2, 330, lw, navy="#ffffff", yellow=YELLOW))
    d1, w1 = text_path("unidec", FONT_BOLD, 300, 0, 0, anchor="start")
    d2, w2 = text_path("r", FONT_BOLD, 300, 0, 0, anchor="start")
    x0 = CX - (w1 + w2) / 2
    b.append(f'<g transform="translate({x0:.1f},1360)">'
             f'<path fill="#ffffff" d="{d1}"/>'
             f'<path fill="{YELLOW}" transform="translate({w1:.1f},0)" '
             f'd="{d2}"/></g>')
    b.append(border(YELLOW, 70))
    b.append(url("www.bioconductor.org", "#ffffff", 58))
    return svg("\n".join(b), "unidecr")


## --------------------------------------------------------------------
## Variant C: minimal, logo-first, light
## --------------------------------------------------------------------
def variant_c():
    b = [CLIP, f'<path d="{poly(hex_points(R))}" fill="#ffffff"/>',
         '<g clip-path="url(#hexclip)">']
    ## yellow lower band, like the D counter
    b.append(f'<path d="M0,1620L{W},1460L{W},{H}L0,{H}Z" fill="{YELLOW}"/>')
    b.append('</g>')
    lw = 1000
    b.append(logo(CX - lw / 2, 300, lw))
    d1, w1 = text_path("unidecr", FONT_BOLD, 300, 0, 0, anchor="start")
    b.append(f'<g transform="translate({CX - w1 / 2:.1f},1300)">'
             f'<path fill="{NAVY}" d="{d1}"/></g>')
    b.append(border(NAVY, 70))
    b.append(url("www.bioconductor.org", NAVY, 58))
    return svg("\n".join(b), "unidecr")


if __name__ == "__main__":
    out = sys.argv[1]
    for k, f in {"a": variant_a, "b": variant_b, "c": variant_c}.items():
        open(f"{out}/logo-{k}.svg", "w").write(f())
