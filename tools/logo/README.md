# unidecr hex logo

Provisional. Variant B is the current choice.

## Variants

| File | Idea |
|------|------|
| `variants/logo-a.*` | RforMassSpectrometry family look: white hex, grey border, the coloured "light beams" of the Spectra/MsCoreUtils stickers, a simulated native m/z spectrum, an arrow and the deconvolved mass spectrum, UniDec logo below. |
| `variants/logo-b.*` | UniDec brand: navy hex, yellow border, UniDec logo with the U knocked out in white, native spectrum below the name. Currently copied to `man/figures/`. |
| `variants/logo-c.*` | Minimal: white hex, navy border, UniDec logo, native spectrum filled in UniDec yellow below the name. |

The spectra are simulated (`native_ms()` in `make_logos.py`): a
~50 kDa protein with a Gaussian charge-state envelope, adduct tails to
high m/z, a minor ligand-bound species and a low-m/z noise hump.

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
## once: trace the UniDec raster logo into SVG paths
python3 trace_unidec_logo.py path/to/UniDecLogoMR.png .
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
- Variant A borrows the beam motif of the RforMassSpectrometry
  stickers, which are CC-BY-SA 4.0
  (<https://github.com/rformassspectrometry/stickers>). If variant A is
  chosen, credit that repository and release the sticker under
  CC-BY-SA 4.0, or agree the use with the RforMassSpectrometry
  maintainers.
- Poppins: SIL Open Font License 1.1. Text is converted to outlines,
  so no font file is distributed.
