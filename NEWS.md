# unidecr 0.99.3

- Internal preprocessing `.preprocessUniDec()`, a port of Python
  UniDec's `tools.dataprep()` for the steps the parity spectra use: m/z
  crop, background subtraction (UniDec subtypes 0 to 3), normalisation,
  intensity threshold, removal of inner zeros and merging of duplicate
  m/z. Settings of steps not ported yet stop with an error. The
  preprocessing parity test now runs and matches Python UniDec exactly
  on GroEL, BSA and POPC nanodisc.
- `make_references.py` writes the raw and preprocessed spectra with 17
  significant digits (full double precision); the reference files were
  regenerated accordingly.
- New dependency: MsCoreUtils.

# unidecr 0.99.2

- The vendored UniDec 1D core in `src/unidec/` is now compiled into the
  package (`-DUNIDEC_R -DUNIDEC_NO_HDF5`, linked only against FFTW).
  It is pinned to a development commit of UniDec until a public
  release contains the changes this needs.
- Internal binding `.runUniDecCore()` runs the deconvolution core on a
  preprocessed spectrum with a UniDec configuration file or a list of
  its keywords. The core parity test against Python UniDec now runs
  (GroEL, BSA, POPC nanodisc) and compares masses on the shared axis.
- Object files are no longer left in source tarballs built on Windows
  (`cleanup.win`, `.Rbuildignore`).

# unidecr 0.99.1

- Package website: `_pkgdown.yml` and a GitHub Actions workflow that
  builds the reference manual, vignette and NEWS with pkgdown.
- Link the single-precision FFTW library: a `configure` script finds
  it via pkg-config on Linux and macOS, Rtools supplies it on Windows.
  New probe `fftwVersion()` returns the linked FFTW version.
- GitHub Actions: R CMD check with R-devel on Linux, macOS and Windows.

# unidecr 0.99.0

- Initial package skeleton: DESCRIPTION, documentation, CITATION,
  vignette, tests and an Rcpp stub (`unidecrVersion()`) that verifies
  the compiled-code toolchain. No UniDec sources are included yet.
