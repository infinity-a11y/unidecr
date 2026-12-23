# Data in inst/extdata

`groel.txt` and `groel_conf.dat` are UniDec's example spectrum of the
chaperonin GroEL (native MS, Orbitrap) and the UniDec settings shipped
with it. They are copied unchanged from UniDec's "Example Data" folder
at release tag v.9.0.2 (commit d2630ed):

- `unidec/bin/Example Data/GroEL UniDec.txt` -> `groel.txt`
- `unidec/bin/Example Data/GroEL UniDec_unidecfiles/GroEL UniDec_conf.dat`
  -> `groel_conf.dat`

Only the file names were changed (spaces are not portable). `groel.txt`
has seven header lines, then tab-separated m/z and intensity columns.

`mass_table.csv` is UniDec's table of common masses and mass shifts,
copied unchanged from `unidec/bin/mass_table.csv` of the same release. It
has no header; the columns are name, mass (Da) and type.

Source: https://github.com/michaelmarty/UniDec (modified BSD license with
a citation clause; same copyright holders and license as the vendored
UniDec sources, see `src/unidec/LICENSE` and `inst/COPYRIGHTS`).

The same spectrum is one of the parity references in
`tests/testthat/ref/groel/` (written by
`tools/parity/make_references.py`).
