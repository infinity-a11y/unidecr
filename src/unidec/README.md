# Vendored UniDec sources

This directory holds a subset of the C sources of UniDec
(<https://github.com/michaelmarty/UniDec>, directory `unidec/src/`).
The source (a release tag, or during development a development commit
of UniDec pinned by hand), commit and SHA-256 sum of every file are
recorded in `UPSTREAM`; the upstream license is in `LICENSE`.

**Do not edit files here by hand.** This directory is managed by
`tools/sync_unidec.R`, which copies a fixed file list from one tagged
UniDec release. While `UPSTREAM` says `Mode: manual`, the files are a
development commit copied by hand and the script
refuses to sync without `--force`. In both cases
`Rscript tools/sync_unidec.R --check` verifies that the files still
match `UPSTREAM`. Changes to UniDec belong upstream.

The files differ from that commit in two points:

- `udcore.c` and `udcore.h` have the build flag `UNIDEC_NO_FFTW`, which
  leaves out DoubleDec, the only step that needs FFTW. The change is
  proposed to UniDec as well.
- The point smoothing keeps its running sums in double instead of float
  (`udcore.c`, `udcore.h`, `udmain.c`, `udstruct.h`). In float, the
  rounding error of a tall peak stays in the sum and changes the weak
  signals at higher m/z. Later development versions of UniDec do the
  same.

The files here remain under UniDec's original copyright and license
(modified BSD with a citation clause; see `LICENSE`).

These files are compiled into the package: `src/Makevars` lists
them and builds them with `-DUNIDEC_R` (R console output and errors
instead of printf/exit), `-DUNIDEC_NO_HDF5` (no HDF5) and
`-DUNIDEC_NO_FFTW` (no FFTW). Our bridge to R is `src/unidec_core.cpp`.
