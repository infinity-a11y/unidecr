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
## Simulated native MS spectrum
## --------------------------------------------------------------------
MZ_LO, MZ_HI = 1300.0, 5000.0
PROTON = 1.00728
SODIUM_SHIFT = 21.98


def native_ms(npts=1400):
    """Simulated native MS spectrum of a ~50 kDa protein.

    Each charge state z is a Gaussian in mass (width sigma_m, i.e.
    sigma_m / z in m/z, so peaks broaden towards high m/z as in real
    data) followed by a decaying series of sodium adducts that gives
    the typical tail to the high-m/z side. The charge-state envelope
    is a slightly skewed Gaussian; a ligand-bound species adds small
    shoulder peaks. A smooth low-m/z hump stands in for chemical noise.
    Returns lists (mz, intensity) with max intensity 1.
    """
    species = [  ## (mass, abundance)
        (50320.0, 1.00),
        (50990.0, 0.18),
    ]
    sigma_m = 560.0
    peaks = []
    for mass, ab in species:
        for z in range(10, 24):
            dz = z - 16.3
            sd = 2.1 if dz < 0 else 2.5      ## skewed envelope
            h = ab * math.exp(-0.5 * (dz / sd) ** 2)
            for n in range(5):                ## Na+ adduct series
                m = mass + n * SODIUM_SHIFT * 3.2
                peaks.append(((m + z * PROTON) / z, h * 0.5 ** n,
                              sigma_m / z))
    mz = [MZ_LO + (MZ_HI - MZ_LO) * i / npts for i in range(npts + 1)]
    out = []
    for x in mz:
        y = sum(h * math.exp(-0.5 * ((x - c) / sd) ** 2)
                for c, h, sd in peaks if abs(x - c) < 6 * sd)
        y += 0.07 * math.exp(-0.5 * ((x - MZ_LO) / 260.0) ** 2)
        out.append(y)
    top = max(out)
    return mz, [v / top for v in out]


MZ, INT = native_ms()


def spectrum_path(xs, ys, x0, x1, base, height):
    lo, hi = xs[0], xs[-1]
    pts = [(x0 + (x - lo) / (hi - lo) * (x1 - x0), base - y * height)
           for x, y in zip(xs, ys)]
    return "M" + "L".join(f"{x:.1f},{y:.1f}" for x, y in pts)


def ground(colour, base=1585, height=345):
    """The spectrum as a landscape: filled down to the bottom of the
    hex in the border colour, so peaks grow out of the frame."""
    d = spectrum_path(MZ, INT, -20, W + 20, base, height)
    return (f'<path d="{d}L{W + 20},{H + 20}L-20,{H + 20}Z" '
            f'fill="{colour}"/>')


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


def url_low(txt, colour, size=58):
    """URL along the lower-right edge, sitting inside the ground."""
    d, _ = text_path(txt, FONT_SEMI, size, 0, 0, anchor="middle")
    mx, my = polar(R * 0.87, -60)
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
    b.append(logo(CX - lw / 2, 765, lw))
    b.append(border(GREY, 60))
    b.append(url_low("www.bioconductor.org", "#ffffff", 58))
    return svg("\n".join(b), "unidecr")


## --------------------------------------------------------------------
## Variant B: UniDec brand colours, dark hex
## --------------------------------------------------------------------
def variant_b():
    b = [CLIP, f'<path d="{poly(hex_points(R))}" fill="{NAVY}"/>',
         '<g clip-path="url(#hexclip)">', ground(YELLOW), '</g>']
    ## logo with the U knocked out in white so it reads on navy
    lw = 800
    b.append(logo(CX - lw / 2, 320, lw, navy="#ffffff", yellow=YELLOW))
    b.append(name("unidec", "r", 290, 1140, "#ffffff", YELLOW))
    b.append(border(YELLOW, 70))
    b.append(url_low("www.bioconductor.org", NAVY, 58))
    return svg("\n".join(b), "unidecr")


## --------------------------------------------------------------------
## Variant C: minimal, logo-first, light
## --------------------------------------------------------------------
def variant_c():
    b = [CLIP, f'<path d="{poly(hex_points(R))}" fill="#ffffff"/>',
         '<g clip-path="url(#hexclip)">', ground(NAVY), '</g>']
    lw = 800
    b.append(logo(CX - lw / 2, 320, lw))
    b.append(name("unidecr", None, 290, 1140, NAVY, None))
    b.append(border(NAVY, 70))
    b.append(url_low("www.bioconductor.org", YELLOW, 58))
    return svg("\n".join(b), "unidecr")


if __name__ == "__main__":
    out = sys.argv[1]
    for k, f in {"a": variant_a, "b": variant_b, "c": variant_c}.items():
        open(f"{out}/logo-{k}.svg", "w").write(f())
