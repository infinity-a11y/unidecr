# UniDec results

A `UniDecResult` holds the result of
[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/reference/deconvoluteUniDec.md):
the input spectra (a
[Spectra::Spectra](https://rdrr.io/pkg/Spectra/man/Spectra.html)
object), the
[UniDecParam](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)
used, and UniDec's result for each spectrum. The result of one spectrum
is its preprocessed spectrum, the deconvolved mass distribution, the
fitted spectrum, the charge state grids, the picked peaks with their
scores, and the fit statistics (R-squared, UniScore).

The input spectra stay as they are: masses are never written into their
m/z values. The accessors below hand out the results as new `Spectra`
objects and tables. Each new `Spectra` has one spectrum per input
spectrum, in the same order, with the input's spectra variables (such as
`rtime` or `dataOrigin`) and an in-memory backend.

`UniDecResult()` returns an empty object.

## Usage

``` r
processedSpectra(object, ...)

massSpectra(object, ...)

massPeaks(object, ...)

uniScore(object, ...)

rSquared(object, ...)

param(object, ...)

UniDecResult()

# S4 method for class 'UniDecResult'
length(x)

# S4 method for class 'UniDecResult'
spectra(object, ...)

# S4 method for class 'UniDecResult'
x[i, j, ..., drop = FALSE]

# S4 method for class 'UniDecResult'
show(object)

# S4 method for class 'UniDecResult'
param(object, ...)

# S4 method for class 'UniDecResult'
uniScore(object, ...)

# S4 method for class 'UniDecResult'
rSquared(object, ...)

# S4 method for class 'UniDecResult'
processedSpectra(object, ...)

# S4 method for class 'UniDecResult'
fitted(object, ...)

# S4 method for class 'UniDecResult'
massSpectra(object, type = c("profile", "peaks"), ...)

# S4 method for class 'UniDecResult'
massPeaks(object, spectraVariables = character(), ...)

# S4 method for class 'UniDecResult'
pickPeaks(object, param = object@param, ...)
```

## Arguments

- x, object:

  a `UniDecResult`.

- i:

  `integer` or `logical`, the spectra to keep.

- j, drop, ...:

  ignored.

- type:

  for `massSpectra()`: `"profile"` (default) for the mass distributions,
  `"peaks"` for the picked peaks.

- spectraVariables:

  for `massPeaks()`: `character`, spectra variables of the input to add
  to the table, one value per peak.

- param:

  for `pickPeaks()`: a
  [UniDecParam](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)
  whose peak settings are used; defaults to `param(object)`.

## Value

See section *Accessors*. `UniDecResult()` returns an empty
`UniDecResult`.

## Slots

- `spectra`:

  a `Spectra`, the input spectra.

- `param`:

  the
  [UniDecParam](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)
  used.

- `results`:

  `list`, one element per spectrum, each a `list` of the preprocessed
  spectrum (`processed`), the mass distribution (`mass`), the fit
  (`fit`, `baseline`), the peaks (`peaks`), the fit statistics
  (`rsquared`, `uniscore`, `error`, `iterations`), and the charge states
  and grids (`charges`, `mzgrid`, `massgrid`).

- `provenance`:

  `list` with the versions of unidecr, the vendored UniDec code, the
  date of the run, and the number of worker processes and threads per
  worker used.

## Accessors

- `length(object)`: the number of spectra.

- `spectra(object)`: the input spectra.

- `processedSpectra(object)`: the preprocessed spectra (m/z and
  intensity as handed to the deconvolution, normalised if
  `normalizeData = TRUE`).

- `fitted(object)`: the spectra fitted by UniDec, at the m/z values of
  the preprocessed spectra and on their intensity scale.

- `massSpectra(object, type = "profile")`: the deconvolved mass
  distributions. **The `mz` values of these spectra are neutral masses
  in Da**, not m/z; use them only with functions that do not assume m/z
  (plotting, `combineSpectra()`, export, ...). Spectra variables
  `uniScore` and `rSquared` hold the fit statistics. `type = "peaks"`
  returns the picked peaks instead, as centroided spectra (mass,
  height), with the peak scores (`dScore`, `uScore`, `mScore`,
  `csScore`, `fScore`) and the peak width (`fwhm`) as peaks variables.

- `massPeaks(object, spectraVariables = character())`: a `DataFrame`
  with one row per peak of all spectra: `spectrumIndex` (position of the
  spectrum in `object`), the spectra variables of the input named in
  `spectraVariables` (for example a sample name stored as a spectra
  variable), `mass`, `height`, the full width at half maximum (`fwhm`)
  and its bounds (`fwhmLow`, `fwhmHigh`), `badFwhm` (`TRUE` if the width
  could not be measured on both sides), the DScore (`dScore`) and its
  components: uniqueness and fit (`uScore`), mass peak shape (`mScore`),
  charge state distribution (`csScore`) and FWHM (`fScore`).

- `uniScore(object)`, `rSquared(object)`: `numeric`, one value per
  spectrum: UniDec's UniScore and the R-squared of the fit.

- `param(object)`: the
  [UniDecParam](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)
  used.

- `object[i]`: the results of spectra `i` only.

## Picking peaks again

`pickPeaks(object, param)` picks and scores the peaks of every spectrum
again with the peak settings of `param` (`peakMethod`, `peakWindow`,
`peakThreshold`, `normThresh`, `peakNorm` and the `"localMaxima"`
settings), from the stored mass distributions and grids, without running
the deconvolution again. All other settings of `param` must equal those
of `param(object)`; to change them, run
[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/reference/deconvoluteUniDec.md)
again. The result stores `param`. This needs the charge state grids, so
it fails on results made with `keepGrids = FALSE`.

## See also

[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/reference/deconvoluteUniDec.md),
[`UniDecParam()`](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)

## Examples

``` r
UniDecResult()
#> UniDecResult with 0 spectra
#>  Charges 1 to 50, masses 5000 to 500000 Da

## A simulated spectrum of a 20 kDa protein with charges 10 to 20.
mz <- seq(900, 2200, by = 0.5)
centres <- (20000 + 10:20 * 1.007276467) / 10:20
intensity <- rowSums(sapply(centres, function(m)
    exp(-(mz - m)^2 / (2 * 1.5^2))))
res <- deconvoluteUniDec(cbind(mz = mz, intensity = intensity),
    UniDecParam(chargeRange = c(5, 30), massRange = c(10000, 30000)))

massPeaks(res)
#> DataFrame with 1 row and 12 columns
#>   spectrumIndex      mass    height      fwhm   fwhmLow  fwhmHigh   badFwhm
#>       <integer> <numeric> <numeric> <numeric> <numeric> <numeric> <logical>
#> 1             1     20000       100        60     19970     20030     FALSE
#>      dScore    uScore    mScore   csScore    fScore
#>   <numeric> <numeric> <numeric> <numeric> <numeric>
#> 1  0.834778  0.971654  0.859131         1         1
uniScore(res)
#> [1] 0.8347003
rSquared(res)
#> [1] 0.9999071
massSpectra(res)
#> MSn data (Spectra) with 1 spectra in a MsBackendMemory backend:
#>     msLevel     rtime scanIndex
#>   <integer> <numeric> <integer>
#> 1         1        NA        NA
#>  ... 18 more variables/columns.
## Pick peaks again with a lower threshold, without deconvolving again.
p2 <- UniDecParam(chargeRange = c(5, 30), massRange = c(10000, 30000),
    peakThreshold = 0.01)
massPeaks(pickPeaks(res, p2))$mass
#> [1] 10010 20000

pk <- massSpectra(res, type = "peaks")
Spectra::peaksData(pk, columns = Spectra::peaksVariables(pk))[[1L]]
#>      mz intensity fwhm    dScore    uScore    mScore csScore fScore
#> 1 20000       100   60 0.8347778 0.9716536 0.8591311       1      1
```
