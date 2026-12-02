# unidecr hex logo

Provisional. Variant B is the current choice.

## Variants

| File | Idea |
|------|------|
| `variants/logo-a.*` | RforMassSpectrometry family look: white hex, grey border, the coloured "light beams" of the Spectra/MsCoreUtils stickers, name on top, UniDec logo, spectrum ground in the grey of the border. |
| `variants/logo-b.*` | UniDec brand: navy hex, yellow border, UniDec logo with the U knocked out in white, spectrum ground in the yellow of the border. Currently copied to `man/figures/`. |
| `variants/logo-c.*` | Minimal: white hex, navy border, UniDec logo, spectrum ground in the navy of the border. |

The spectrum is real data: UniDec's bundled native MS example of the
~800 kDa GroEL 14-mer ("Example Data/GroEL UniDec.txt", Orbitrap).
`bin_spectrum.py` centres a 2300 m/z window on the charge-state
envelope, bins it and broadens the peaks slightly (Gaussian, sd
11 m/z) so they read at sticker size; peak positions, spacing and
relative intensities are those of the measurement. It is drawn as a
landscape filled down to the hex edge in the border colour, so the
peaks grow out of the frame.

The UniDec logo is centred optically, not by its bounding box:
`optical_x()` shifts it until the outline has the same clearance to
the left and right hex edges, because the square top of the U would
otherwise sit closer to the edge than the curve of the D.

All variants use the hexSticker geometry (pointy-top hexagon,
181 x 209 px, aspect 0.866), the package name in Poppins Bold converted
to outlines, and `www.bioconductor.org` along the lower-right edge as on
other Bioconductor stickers. PNGs are rendered at 4x (724 x 836 px) so
they stay sharp on high-resolution screens.

## Placement in the package

- `man/figures/logo.png` and `man/figures/logo.svg`: the location
  pkgdown and `usethis::use_logo()` expect. pkgdown picks the logo up
  automatically for the site header and favicons
  (`pkgdown::build_favicons()`).
- README: the title line carries
  `<img src="man/figures/logo.png" align="right" height="139" alt="unidecr logo" />`,
  the tidyverse/Bioconductor convention.
- Bioconductor: stickers are collected in
  <https://github.com/Bioconductor/BiocStickers> via a pull request
  after acceptance. RforMassSpectrometry keeps its stickers in
  <https://github.com/rformassspectrometry/stickers>.

To switch variant, copy `variants/logo-X.svg` and `.png` over the two
files in `man/figures/`.

## Regenerating

```sh
## once: trace the UniDec raster logo into SVG paths and bin the
## example spectrum (both outputs are committed)
python3 trace_unidec_logo.py path/to/UniDecLogoMR.png .
python3 bin_spectrum.py "path/to/Example Data/GroEL UniDec.txt" groel-spectrum.csv
## build the three SVG variants (needs Poppins TTFs in ./fonts or
## $POPPINS_DIR)
python3 make_logos.py variants
## render PNGs at 4x
for k in a b c; do
    node render.js variants/logo-$k.svg variants/logo-$k.png 181 209 4
done
```

Python needs `fonttools`, `numpy`, `pillow` and `potracer`; rendering
needs Node with Playwright.

## Provenance and licences

- UniDec logo: traced from `unidec/bin/UniDecLogoMR.png` in
  <https://github.com/michaelmarty/UniDec> at commit
  `6ab6d990aec7f319f1129bf580166d66299c0783`. UniDec's licence
  (modified BSD) covers the software; `inst/COPYRIGHTS` credits its
  copyright holders. Variant B recolours the U to white.
- Spectrum: binned and smoothed from UniDec's example file
  `unidec/bin/Example Data/GroEL UniDec.txt` at the same commit
  (UniDec licence).
- Variant A borrows the beam motif of the RforMassSpectrometry
  stickers, which are CC-BY-SA 4.0
  (<https://github.com/rformassspectrometry/stickers>). If variant A is
  chosen, credit that repository and release the sticker under
  CC-BY-SA 4.0, or agree the use with the RforMassSpectrometry
  maintainers.
- Poppins: SIL Open Font License 1.1. Text is converted to outlines,
  so no font file is distributed.
