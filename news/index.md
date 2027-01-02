# Changelog

## unidecr 0.99.28

- Fix: the package can be installed on Windows on ARM again. The faster
  [`exp()`](https://rdrr.io/r/base/Log.html) and
  [`log()`](https://rdrr.io/r/base/Log.html) of 0.99.27 are now used
  only on 64-bit Intel and AMD Windows; on ARM, R’s compiler already
  uses those of Windows.

## unidecr 0.99.27

- Deconvolution is faster on Windows: the core now uses the
  [`exp()`](https://rdrr.io/r/base/Log.html) and
  [`log()`](https://rdrr.io/r/base/Log.html) functions of Windows
  instead of the slower ones that Rtools links into packages. On one
  laptop,
  [`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/reference/deconvoluteUniDec.md)
  took 1.1 s instead of 2.9 s for UniDec’s BSA example spectrum and 1.0
  s instead of 1.6 s for ADH.

## unidecr 0.99.26

- Installing from source no longer needs the FFTW library. UniDec uses
  it only for DoubleDec, an optional step that unidecr does not offer,
  so the core is now built without that step. The results are the same.
- Removed `fftwVersion()`, and the FFTW version from the `provenance` of
  a result.

## unidecr 0.99.25

- `deconvolute()` is now
  [`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/reference/deconvoluteUniDec.md),
  so that it no longer has the same name as the function in the
  granulator package. It is a plain function instead of an S4 generic
  and takes the same input as before: a `Spectra` object, a matrix or a
  data frame. An unknown argument is now an error; before, it was
  ignored.
- Removed the note on slower runs on Windows from the help and the
  vignette. It named the FFTW library as the reason, but the settings
  that unidecr supports never call FFTW.

## unidecr 0.99.24

- The compiled functions can be called only through their registered
  symbols (`R_forceSymbols()`), as `R CMD check` asks on R-devel.
  Nothing changes for users.

## unidecr 0.99.23

- Fix: a spectrum with several hundred thousand closely spaced data
  points could crash R. `deconvolute()` now stops with a message if the
  deconvolution would need more than 4.3 GB for the peak shapes.
- The help of `deconvolute()` and the vignette no longer recommend
  [`Spectra::combineSpectra()`](https://rdrr.io/pkg/Spectra/man/combineSpectra.html)
  alone for scans whose m/z values differ. The vignette shows how to
  interpolate them onto a common axis first.

## unidecr 0.99.22

- `deconvolute(cores = )` without OpenMP (Apple’s default compiler on
  macOS) starts one worker per spectrum, up to `cores`. Before, cores
  stayed idle with fewer spectra than `cores`. The number of threads in
  the result’s `provenance` is then always 1.

## unidecr 0.99.21

- Fix: on Linux, `deconvolute(cores = )` no longer hangs when workers
  with several threads start after a run with threads in the same R
  session.
- Fix: results no longer change under `options(OutDec = ",")`; the
  settings then reached the core without their decimals. This also
  stopped
  [`writeUniDecConfig()`](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md).
- `deconvolute()` stops before the first deconvolution if a spectrum has
  no data points, and reports the error of a spectrum itself instead of
  BiocParallel’s summary. Messages name the settings to check.
- The UniDec core no longer prints to the console. A spectrum in which
  UniDec finds no masses gives a warning with its number.
- [`UniDecParam()`](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)
  rejects settings that could only fail later or be ignored: infinite
  values (except in `mzRange`), `rawFlag` 2 and 3, `variablePw` other
  than 0, and `mzBinSize` below 1 with `linFlag` 2.
- Scoring many peaks and the background types 2 and 5 are faster, with
  the same results.
- Removed `unidecrVersion()`, a placeholder from the package set-up.

## unidecr 0.99.20

- `deconvolute()` no longer checks for the removed `threads` argument;
  use `cores`.

## unidecr 0.99.19

- The help of `deconvolute()` and the vignette note that deconvolution
  is about three times slower on Windows than on Linux on the same
  computer.

## unidecr 0.99.18

- `deconvolute(cores = )` replaces `threads`: one number, the cores to
  use in total (default 1). unidecr splits them between BiocParallel
  workers and OpenMP threads by the number of spectra, following the
  rule in `?deconvolute`, and records the split in the result’s
  provenance. `BPPARAM` now defaults to `NULL` (chosen from `cores`); a
  `BPPARAM` given by the user is still used, with `cores` divided among
  its workers as threads. Passing `threads` gives an error that points
  to `cores`.

## unidecr 0.99.17

- Documentation: README, package help page
  ([`?unidecr`](https://infinity-a11y.github.io/unidecr/reference/unidecr-package.md))
  and the DESCRIPTION title and description now describe the working 1D
  workflow instead of a skeleton; the README has a short example.

## unidecr 0.99.16

- The UniDec core is built with OpenMP where the compiler supports it
  (not Apple’s default compiler on macOS). `deconvolute(threads = )`
  sets the number of threads for the deconvolution of each spectrum; the
  default is one, and unidecr always sets the count itself, so OpenMP
  never takes every core on its own. Results are the same with any
  number of threads. The help of `deconvolute()` and the vignette
  explain how to combine `threads` with `BPPARAM`.

## unidecr 0.99.15

- The vendored UniDec core is updated to a newer development commit
  (b70e46a). Its header helpers are now `static inline`, so unoptimised
  builds (for example with `-O0`) load, and its configuration reader
  names the charge peak shape `psfunz`. unidecr now writes `psfunz`;
  [`readUniDecConfig()`](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)
  still reads the older keyword `zpsfn`.

## unidecr 0.99.14

- `plotUniDec(object, i, panels = )` chooses the panels and their order
  from `"raw"` (new: the input spectrum), `"fit"`, `"mass"` and
  `"charges"`. Without grids (`keepGrids = FALSE`) the default leaves
  out the charge state panel with a message.

## unidecr 0.99.13

- The charge state grids in a `UniDecResult` are stored compressed and
  without loss (single precision, as UniDec computes them, and gzip),
  about 9 times smaller on UniDec’s example spectra. The help of
  `keepGrids` gives typical sizes.

## unidecr 0.99.12

- `massPeaks(object, spectraVariables = )` adds spectra variables of the
  input, such as a sample name, to the peak table, so a series of
  samples can be deconvolved in one call and compared (batch mode, as
  UniDec’s MetaUniDec).

## unidecr 0.99.11

- `writeUniDecConfig(object, file)` writes a `UniDecParam` as a UniDec
  configuration file (`_conf.dat`), so that settings chosen in R can be
  opened in UniDec. It reads back to the same `UniDecParam` with
  [`readUniDecConfig()`](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md).

## unidecr 0.99.10

- ggplot2 plots of results:
  [`plotUniDec()`](https://infinity-a11y.github.io/unidecr/reference/plotUniDec.md)
  (overview: spectrum and fit, mass distribution, charge states),
  [`plotFit()`](https://infinity-a11y.github.io/unidecr/reference/plotUniDec.md),
  [`plotMassSpectrum()`](https://infinity-a11y.github.io/unidecr/reference/plotUniDec.md),
  [`plotChargeStates()`](https://infinity-a11y.github.io/unidecr/reference/plotUniDec.md)
  and
  [`plotMassPeaks()`](https://infinity-a11y.github.io/unidecr/reference/plotUniDec.md).
- `readUniDecConfig(file, ...)` takes settings that replace those of the
  file.
- UniDec’s GroEL example spectrum and its settings are in `inst/extdata`
  (`groel.txt`, `groel_conf.dat`).
- The vignette now walks through a deconvolution of GroEL.

## unidecr 0.99.9

- `preprocessUniDec(object, param)` adds UniDec’s preprocessing to the
  processing queue of a `Spectra` (lazy, through
  [`addProcessing()`](https://rdrr.io/pkg/ProtGenerics/man/processingQueue.html)).
  `deconvolute()` gains `preprocess = TRUE`; use `preprocess = FALSE`
  for spectra preprocessed this way. `deconvolute()` warns if UniDec
  preprocessing is queued and would run twice.
- `pickPeaks(object, param)` on a `UniDecResult` picks and scores peaks
  again with new peak settings, from the stored mass distributions and
  grids, without deconvolving again.

## unidecr 0.99.8

- Accessors on `UniDecResult`:
  [`processedSpectra()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`massSpectra()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
  return `Spectra` objects (one spectrum per input spectrum, with the
  input’s spectra variables); `massSpectra(type = "peaks")` returns the
  picked peaks as centroided spectra with the peak scores as peaks
  variables.
  [`massPeaks()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
  returns one `DataFrame` of all peaks and scores;
  [`uniScore()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md),
  [`rSquared()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
  and
  [`param()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
  return the fit statistics and the parameters.
- The help of `UniDecParam` explains `peakThreshold` values above 1
  (noise multiples, as in UniDec).

## unidecr 0.99.7

- New generic `deconvolute(object, param, ...)` with methods for
  `Spectra` and for a peaks matrix or data frame (columns `mz`,
  `intensity`) with a `UniDecParam`. It runs UniDec’s 1D workflow on
  each spectrum (preprocessing, deconvolution, peak picking and
  scoring), optionally in parallel through BiocParallel (`BPPARAM`,
  default
  [`SerialParam()`](https://rdrr.io/pkg/BiocParallel/man/SerialParam-class.html));
  `keepGrids = FALSE` drops the charge state grids.
- New result class `UniDecResult`: the input `Spectra`, the
  `UniDecParam`, one result per spectrum and the versions used, with
  [`length()`](https://rdrr.io/r/base/length.html), `spectra()`, `[` and
  `show()`.
- The preprocessing now honours `smoothMethod` and `backgroundMethod` of
  `UniDecParam`: the MsCoreUtils methods take their width from
  `smoothWidth` and `backgroundWidth`.

## unidecr 0.99.6

- New parameter class `UniDecParam` (extends ProtGenerics’ `Param`) with
  a same-name constructor, validity checks and a grouped `show()`
  method. It holds every setting of the 1D UniDec workflow:
  preprocessing, deconvolution and peak picking, with Python UniDec’s
  defaults. Everyday settings have descriptive names (`chargeRange`,
  `massRange`, `peakWidth`, …); expert settings keep UniDec’s keyword in
  camelCase. The help page lists the UniDec keyword of every setting.
- [`readUniDecConfig()`](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)
  reads a UniDec configuration file into a `UniDecParam`; it stops for
  ion mobility, charge detection, isotope mode and double deconvolution.

## unidecr 0.99.5

- Internal peak picking `.pickPeaks()` with a `method` argument:
  `"unidec"` (default) is a port of Python UniDec’s `peakdetect()`;
  `"localMaxima"` is the peak picking of
  [`Spectra::pickPeaks()`](https://rdrr.io/pkg/Spectra/man/addProcessing.html)
  (MsCoreUtils `localMaxima()`, `noise()` and `refineCentroids()`).
- Port of Python UniDec’s peak normalisation, FWHM
  (`peaks_error_FWHM()`) and DScore/UniScore (`dscore()`):
  `.normalizePeaks()`, `.peaksFwhm()`, `.scorePeaks()`. Peaks from any
  picking method are scored the same way.
- `.runUniDecCore()` also returns the charge states and the m/z and mass
  grids per charge state, which the scores need.
- `.runUniDec()` runs the whole workflow on a raw spectrum:
  preprocessing, deconvolution, peak picking and scores.
- `.preprocessUniDec()` now also runs peak detection for a negative
  `reductionpercent`; only isotope mode is left out of the preprocessing
  port.
- Two more parity references from UniDec’s example data, ADH and GroEL
  HCD, and a preprocessing variant for peak detection. The pipeline
  parity test runs on all five spectra.
- Unit tests ported from UniDec’s `tests/test_tools_peaks.py`.

## unidecr 0.99.4

- `.preprocessUniDec()` now runs every step of Python UniDec’s
  `tools.dataprep()` except peak detection (negative `reductionpercent`)
  and isotope mode: smash windows, detector efficiency correction,
  Gaussian smoothing, linearisation (linflag 0 to 4), background
  subtypes 4 (polynomial) and 5 (Savitzky-Golay) and data reduction.
- Smoothing and background subtraction take a `method` argument: the
  UniDec method is the default; MsCoreUtils’ moving average, weighted
  moving average and Savitzky-Golay smoothers and its SNIP, TopHat,
  ConvexHull and median baselines are offered as alternatives.
- `make_references.py --prep` writes 16 extra preprocessing references
  to `tests/testthat/ref/prep/`, each switching on one setting (or a
  combination) on the GroEL spectrum; all match Python UniDec to 1e-9.
- Unit tests ported from UniDec’s `tests/test_tools_preprocessing.py`.

## unidecr 0.99.3

- Internal preprocessing `.preprocessUniDec()`, a port of Python
  UniDec’s `tools.dataprep()` for the steps the parity spectra use: m/z
  crop, background subtraction (UniDec subtypes 0 to 3), normalisation,
  intensity threshold, removal of inner zeros and merging of duplicate
  m/z. Settings of steps not ported yet stop with an error. The
  preprocessing parity test now runs and matches Python UniDec exactly
  on GroEL, BSA and POPC nanodisc.
- `make_references.py` writes the raw and preprocessed spectra with 17
  significant digits (full double precision); the reference files were
  regenerated accordingly.
- New dependency: MsCoreUtils.

## unidecr 0.99.2

- The vendored UniDec 1D core in `src/unidec/` is now compiled into the
  package (`-DUNIDEC_R -DUNIDEC_NO_HDF5`, linked only against FFTW). It
  is pinned to a development commit of UniDec until a public release
  contains the changes this needs.
- Internal binding `.runUniDecCore()` runs the deconvolution core on a
  preprocessed spectrum with a UniDec configuration file or a list of
  its keywords. The core parity test against Python UniDec now runs
  (GroEL, BSA, POPC nanodisc) and compares masses on the shared axis.
- Object files are no longer left in source tarballs built on Windows
  (`cleanup.win`, `.Rbuildignore`).

## unidecr 0.99.1

- Package website: `_pkgdown.yml` and a GitHub Actions workflow that
  builds the reference manual, vignette and NEWS with pkgdown.
- Link the single-precision FFTW library: a `configure` script finds it
  via pkg-config on Linux and macOS, Rtools supplies it on Windows. New
  probe `fftwVersion()` returns the linked FFTW version.
- GitHub Actions: R CMD check with R-devel on Linux, macOS and Windows.

## unidecr 0.99.0

- Initial package skeleton: DESCRIPTION, documentation, CITATION,
  vignette, tests and an Rcpp stub (`unidecrVersion()`) that verifies
  the compiled-code toolchain. No UniDec sources are included yet.
