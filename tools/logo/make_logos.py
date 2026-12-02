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


def native_ms(mz_lo, mz_hi, npts=900, seed=7):
    """Simulated native MS spectrum of a ~50 kDa protein.

    Main species with a Gaussian charge-state envelope, peaks with a
    tail to high m/z (salt and solvent adducts), a minor ligand-bound
    species, a low-m/z chemical-noise hump and a little baseline noise.
    Returns lists (mz, intensity) with max intensity 1.
    """
    import random
    rng = random.Random(seed)
    species = [  ## (mass, relative abundance, z centre, z sd)
        (50320.0, 1.00, 16.0, 2.2),
        (50980.0, 0.22, 16.0, 2.2),
    ]
    peaks = []
    for mass, ab, zc, zsd in species:
        for z in range(9, 25):
            h = ab * math.exp(-0.5 * ((z - zc) / zsd) ** 2)
            if h > 0.01:
                peaks.append(((mass + z * 1.00728) / z, h, z))
    mz = [mz_lo + (mz_hi - mz_lo) * i / npts for i in range(npts + 1)]
    out = []
    for x in mz:
        y = 0.0
        for c, h, z in peaks:
            sd = 230.0 / z           ## mass heterogeneity / z
            d = x - c
            if d < 0:
                y += h * math.exp(-0.5 * (d / sd) ** 2)
            else:                    ## adduct tail to high m/z
                y += h * math.exp(-0.5 * (d / (2.4 * sd)) ** 2)
        hump = 0.06 * (mz_hi - mz_lo)
        y += 0.10 * math.exp(-0.5 * ((x - mz_lo) / hump) ** 2)
        y += 0.012 * rng.random()
        out.append(y)
    m = max(out)
    return mz, [v / m for v in out]


def deconvolved_ms(npts=300):
    """Zero-charge mass spectrum matching native_ms(): main peak with
    an adduct shoulder and the minor ligand-bound species."""
    mass = [49800 + 1700 * i / npts for i in range(npts + 1)]
    out = []
    for x in mass:
        y = math.exp(-0.5 * ((x - 50320) / 45) ** 2)
        y += 0.25 * math.exp(-0.5 * ((x - 50420) / 60) ** 2)
        y += 0.22 * math.exp(-0.5 * ((x - 50980) / 45) ** 2)
        out.append(y)
    m = max(out)
    return mass, [v / m for v in out]


def spectrum_path(xs, ys, x0, x1, base, height, closed=False):
    """Map a spectrum onto [x0, x1] with baseline y = base."""
    lo, hi = xs[0], xs[-1]
    pts = [(x0 + (x - lo) / (hi - lo) * (x1 - x0), base - y * height)
           for x, y in zip(xs, ys)]
    d = "M" + "L".join(f"{x:.1f},{y:.1f}" for x, y in pts)
    if closed:
        d += f"L{x1:.1f},{base:.1f}L{x0:.1f},{base:.1f}Z"
    return d


MZ, INT = native_ms(1800, 5000)
MASS, DEC = deconvolved_ms()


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


def silhouette(x0, x1, base, top, fill, fill_opacity, stroke, sw):
    """Filled native spectrum with outline and baseline."""
    d = spectrum_path(MZ, INT, x0, x1, base, top)
    dc = spectrum_path(MZ, INT, x0, x1, base, top, True)
    return (f'<path d="{dc}" fill="{fill}" fill-opacity="{fill_opacity}"/>'
            f'<path d="{d}" fill="none" stroke="{stroke}" '
            f'stroke-width="{sw}" stroke-linejoin="round"/>'
            f'<path d="M{x0 - 10},{base}L{x1 + 10},{base}" '
            f'stroke="{stroke}" stroke-width="{sw}" '
            f'stroke-linecap="round"/>')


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
    b.append(name("unidec", "r", 330, 660, NAVY, R_BLUE))
    ## native m/z spectrum -> arrow -> deconvolved mass spectrum
    base, top = 1110, 340
    b.append(f'<path d="{spectrum_path(MZ, INT, 200, 1110, base, top, True)}"'
             f' fill="{NAVY}" fill-opacity="0.18"/>')
    b.append(f'<path d="{spectrum_path(MZ, INT, 200, 1110, base, top)}" '
             f'fill="none" stroke="{NAVY}" stroke-width="11" '
             f'stroke-linejoin="round"/>')
    b.append(f'<path d="M1135,{base - 150}l95,0m-34,-34l34,34l-34,34" '
             f'fill="none" stroke="{NAVY}" stroke-width="18" '
             f'stroke-linecap="round" stroke-linejoin="round"/>')
    dd = spectrum_path(MASS, DEC, 1250, 1540, base, top, True)
    b.append(f'<path d="{dd}" fill="{YELLOW}" stroke="#B8920F" '
             f'stroke-width="10" stroke-linejoin="round"/>')
    b.append(f'<path d="M190,{base}L1550,{base}" stroke="{NAVY}" '
             f'stroke-width="9"/>')
    lw = 600
    b.append(logo(CX - lw / 2, 1170, lw))
    b.append(border(GREY, 60))
    b.append(url("www.bioconductor.org", TEXT, 58))
    return svg("\n".join(b), "unidecr")


## --------------------------------------------------------------------
## Variant B: UniDec brand colours, dark hex
## --------------------------------------------------------------------
def variant_b():
    b = [CLIP, f'<path d="{poly(hex_points(R))}" fill="{NAVY}"/>',
         silhouette(240, 1280, 1565, 360, YELLOW, 0.5, YELLOW, 12)]
    ## logo with the U knocked out in white so it reads on navy
    lw = 800
    b.append(logo(CX - lw / 2, 330, lw, navy="#ffffff", yellow=YELLOW))
    b.append(name("unidec", "r", 290, 1150, "#ffffff", YELLOW))
    b.append(border(YELLOW, 70))
    b.append(url("www.bioconductor.org", "#ffffff", 58))
    return svg("\n".join(b), "unidecr")


## --------------------------------------------------------------------
## Variant C: minimal, logo-first, light
## --------------------------------------------------------------------
def variant_c():
    b = [CLIP, f'<path d="{poly(hex_points(R))}" fill="#ffffff"/>',
         silhouette(240, 1280, 1565, 360, YELLOW, 1, NAVY, 10)]
    lw = 800
    b.append(logo(CX - lw / 2, 330, lw))
    b.append(name("unidecr", None, 290, 1150, NAVY, None))
    b.append(border(NAVY, 70))
    b.append(url("www.bioconductor.org", NAVY, 58))
    return svg("\n".join(b), "unidecr")


if __name__ == "__main__":
    out = sys.argv[1]
    for k, f in {"a": variant_a, "b": variant_b, "c": variant_c}.items():
        open(f"{out}/logo-{k}.svg", "w").write(f())
