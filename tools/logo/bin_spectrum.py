## Bin a raw UniDec example spectrum for the logo silhouette.
##
## Source: "unidec/bin/Example Data/GroEL UniDec.txt" (native MS of the
## ~800 kDa GroEL 14-mer, Orbitrap), UniDec commit 6ab6d99,
## https://github.com/michaelmarty/UniDec (modified BSD licence).
##
## Usage: python3 bin_spectrum.py "GroEL UniDec.txt" groel-spectrum.csv
## Keeps the maximum per bin, then broadens the peaks slightly.
import sys

import numpy as np

WIDTH, NBINS = 2300.0, 900
SMOOTH_MZ = 11.0  ## Gaussian sd: Orbitrap -> Q-TOF-like resolution


def read_xy(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            parts = line.replace(",", " ").split()
            try:
                rows.append((float(parts[0]), float(parts[1])))
            except (ValueError, IndexError):
                continue  ## header lines
    return np.array(rows)


def main(src, dst):
    d = read_xy(src)
    x, y = d[:, 0], d[:, 1]
    ## centre the window on the charge-state envelope
    w = y ** 2
    centre = float((x * w).sum() / w.sum())
    MZ_LO, MZ_HI = centre - WIDTH / 2, centre + WIDTH / 2
    keep = (x >= MZ_LO) & (x <= MZ_HI)
    x, y = x[keep], y[keep]
    edges = np.linspace(MZ_LO, MZ_HI, NBINS + 1)
    idx = np.clip(np.digitize(x, edges) - 1, 0, NBINS - 1)
    yb = np.zeros(NBINS)
    np.maximum.at(yb, idx, y)
    ## stylise: broaden peaks so they read at sticker size; positions,
    ## spacing and relative intensities stay those of the real data
    step = (MZ_HI - MZ_LO) / NBINS
    k = np.arange(-40, 41) * step
    kern = np.exp(-0.5 * (k / SMOOTH_MZ) ** 2)
    yb = np.convolve(yb, kern / kern.sum(), mode="same")
    yb = yb / yb.max()
    mid = (edges[:-1] + edges[1:]) / 2
    with open(dst, "w") as fh:
        fh.write("mz,intensity\n")
        for m, v in zip(mid, yb):
            fh.write(f"{m:.2f},{v:.5f}\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
