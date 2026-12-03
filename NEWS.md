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
