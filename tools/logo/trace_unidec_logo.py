## Trace the UniDec logo (raster PNG) into two SVG path strings, one per
## colour. Run once; the output (unidec-logo-*.d) is committed.
##
## Source: UniDec unidec/bin/UniDecLogoMR.png (583 x 399 px), commit
## 6ab6d990aec7f319f1129bf580166d66299c0783 of
## https://github.com/michaelmarty/UniDec
##
## Usage: python3 trace_unidec_logo.py UniDecLogoMR.png OUTDIR
## Needs: numpy, pillow, potracer (pip install potracer)
import sys

import numpy as np
import potrace
from PIL import Image

SCALE = 4  ## upsample before tracing for smoother curves
NAVY = np.array([0x27, 0x24, 0x52])
YELLOW = np.array([0xF5, 0xD0, 0x48])


def to_path(mask):
    ## potracer treats True as background, hence the inversion
    bm = potrace.Bitmap(~mask)
    try:
        trace = bm.trace(turdsize=50, alphamax=1.0, opticurve=True,
                         opttolerance=0.2)
    except ValueError:
        ## potracer's curve optimiser can hit a math domain error
        trace = bm.trace(turdsize=50, alphamax=1.0, opticurve=False)

    def pt(p):
        return f"{p.x / SCALE:.2f},{p.y / SCALE:.2f}"

    out = []
    for curve in trace:
        out.append("M" + pt(curve.start_point))
        for s in curve.segments:
            if s.is_corner:
                out.append("L" + pt(s.c) + "L" + pt(s.end_point))
            else:
                out.append("C" + pt(s.c1) + " " + pt(s.c2) + " "
                           + pt(s.end_point))
        out.append("Z")
    return "".join(out)


def main(png, outdir):
    im = Image.open(png).convert("RGBA")
    im = im.resize((im.width * SCALE, im.height * SCALE), Image.LANCZOS)
    a = np.asarray(im).astype(float)
    rgb, alpha = a[..., :3], a[..., 3]
    d_navy = np.linalg.norm(rgb - NAVY, axis=-1)
    d_yellow = np.linalg.norm(rgb - YELLOW, axis=-1)
    opaque = alpha > 128
    masks = {"navy": opaque & (d_navy < d_yellow),
             "yellow": opaque & (d_yellow <= d_navy)}
    for name, mask in masks.items():
        with open(f"{outdir}/unidec-logo-{name}.d", "w") as fh:
            fh.write(to_path(mask))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
