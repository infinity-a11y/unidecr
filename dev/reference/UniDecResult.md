# UniDec results

A `UniDecResult` holds the result of
[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md):
the input spectra (a
[Spectra::Spectra](https://rdrr.io/pkg/Spectra/man/Spectra.html)
object), the
[UniDecParam](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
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

failures(object, ...)

param(object, ...)

UniDecResult()

# S4 method for class 'UniDecResult'
length(x)

# S4 method for class 'UniDecResult'
spectra(object, ...)

# S4 method for class 'UniDecResult,ANY,ANY,ANY'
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
failures(object, ...)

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

- ...:

  not used; `pickPeaks()` warns about a further argument.

- x, object:

  a `UniDecResult`.

- i:

  `integer` or `logical`, the spectra to keep.

- j, drop:

  ignored.

- type:

  for `massSpectra()`: `"profile"` (default) for the mass distributions,
  `"peaks"` for the picked peaks.

- spectraVariables:

  for `massPeaks()`: `character`, spectra variables of the input to add
  to the table, one value per peak.

- param:

  for `pickPeaks()`: a
  [UniDecParam](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
  whose peak settings are used; defaults to `param(object)`.

## Value

See section *Accessors*. `UniDecResult()` returns an empty
`UniDecResult`.

## Slots

- `spectra`:

  a `Spectra`, the input spectra.

- `param`:

  the
  [UniDecParam](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
  used.

- `results`:

  `list`, one element per spectrum, each a `list` of the preprocessed
  spectrum (`processed`), the mass distribution (`mass`), the fit
  (`fit`, `baseline`), the peaks (`peaks`), the fit statistics
  (`rsquared`, `uniscore`, `error`, `iterations`), and the charge states
  and grids (`charges`, `mzgrid`, `massgrid`). After
  [`matchSpecies()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchSpecies.md)
  also a `DataFrame` with one row per peak (`matches`). A failed
  spectrum has empty elements, and its error message in `failure`.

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
  height), with the numeric values and scores of `massPeaks()` (`area`
  to `sdMass`, `dScore` to `fScore`) as peaks variables.

- `massPeaks(object, spectraVariables = character())`: a `DataFrame`
  with one row per peak of all spectra: `spectrumIndex` (position of the
  spectrum in `object`), the spectra variables of the input named in
  `spectraVariables` (for example a sample name stored as a spectra
  variable), `mass`, `height`, the values described in section *Peak
  values* (`area`, `centroid`, `avgCharge`, `sdCharge`, `sdMass`), the
  full width at half maximum (`fwhm`) and its bounds (`fwhmLow`,
  `fwhmHigh`), `badFwhm` (`TRUE` if the width could not be measured on
  both sides), the DScore (`dScore`) and its components: uniqueness and
  fit (`uScore`), mass peak shape (`mScore`), charge state distribution
  (`csScore`) and FWHM (`fScore`). After
  [`matchSpecies()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchSpecies.md),
  further columns name the species of each peak (`species`, `matchMass`,
  `matchError`, `matchPpm`, `nMatches`, `counts`).

- `uniScore(object)`, `rSquared(object)`: `numeric`, one value per
  spectrum: UniDec's UniScore and the R-squared of the fit.

- `failures(object)`: `character`, one value per spectrum: the error
  message if the spectrum could not be deconvolved, `NA` if it could.
  See section *Failed spectra*.

- `param(object)`: the
  [UniDecParam](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
  used.

- `object[i]`: the results of spectra `i` only.

## Failed spectra

A spectrum that
[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md)
could not deconvolve keeps its place in the result, so results and input
spectra always match by position. It has no peaks and `NA` as UniScore
and R-squared, its spectra from the accessors are empty,
[`quantify()`](https://infinity-a11y.github.io/unidecr/dev/reference/quantify.md)
gives `NA` for it, and plots of it are an error.
`object[is.na(failures(object))]` keeps the other spectra only.

## Peak values

Besides mass and height, `massPeaks()` gives for each peak, computed as
in UniDec's peak export:

- `area`: the area of the mass distribution around the peak. The setting
  `integrationRange` of
  [UniDecParam](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
  sets the masses it covers; by default they reach `peakWindow` to
  either side, which includes neighbouring peaks that are closer than
  that. Like the heights, areas are relative: with the default
  `peakNorm`, the largest area of a spectrum is 100. Areas compare peaks
  of different width better than heights do.

- `centroid`: the centre of gravity (Da) of the peak within its full
  width at half maximum. Unlike `mass`, the highest point, it is not
  tied to the mass bins.

- `avgCharge`, `sdCharge`: the average charge state of the peak and its
  standard deviation, weighted by the deconvolved intensity at each
  charge state. Charges are positive numbers in negative mode too.

- `sdMass`: how far the charge states disagree about the mass (Da): the
  intensity-weighted standard deviation of the mass at which each charge
  state has its maximum. A large value points to a wrong peak width,
  wrong charges or overlapping species. It is made of whole mass bins,
  so it is 0 if all charge states agree on the bin, and values below
  `massBinSize` are not resolved. For weak peaks it is only a rough
  guide: rounding differences between computers can move it by a few
  mass bins. It does not include errors that all charge states share,
  such as the m/z calibration, and is not the width of the peak.

A value that has no signal to be computed from is `NA`.

## Picking peaks again

`pickPeaks(object, param)` picks and scores the peaks of every spectrum
again with the peak settings of `param` (`peakMethod`, `peakWindow`,
`peakThreshold`, `normThresh`, `peakNorm`, `integrationRange` and the
`"localMaxima"` settings), from the stored mass distributions and grids,
without running the deconvolution again. All other settings of `param`
must equal those of `param(object)`; to change them, run
[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md)
again. The result stores `param`. This needs the charge state grids, so
it fails on results made with `keepGrids = FALSE`. Matches from
[`matchSpecies()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchSpecies.md)
are dropped; match the new peaks again.

## See also

[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md),
[`UniDecParam()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md),
[`matchSpecies()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchSpecies.md)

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

failures(res)
#> [1] NA
massPeaks(res)
#> DataFrame with 1 row and 17 columns
#>   spectrumIndex      mass    height      area  centroid avgCharge  sdCharge
#>       <integer> <numeric> <numeric> <numeric> <numeric> <numeric> <numeric>
#> 1             1     20000       100       100   19999.7   15.0169   3.13265
#>      sdMass      fwhm   fwhmLow  fwhmHigh   badFwhm    dScore    uScore
#>   <numeric> <numeric> <numeric> <numeric> <logical> <numeric> <numeric>
#> 1         0        60     19970     20030     FALSE  0.836377  0.974676
#>      mScore   csScore    fScore
#>   <numeric> <numeric> <numeric>
#> 1  0.858108         1         1
uniScore(res)
#> [1] 0.8362981
rSquared(res)
#> [1] 0.9999053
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
#>      mz intensity area centroid avgCharge sdCharge sdMass fwhm    dScore
#> 1 20000       100  100 19999.75  15.01686 3.132652      0   60 0.8363772
#>      uScore    mScore csScore fScore
#> 1 0.9746765 0.8581075       1      1
```
