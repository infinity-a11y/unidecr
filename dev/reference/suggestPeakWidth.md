# Suggest a peak width and peak shape

`peakWidth` is the setting of
[`UniDecParam()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
that most easily leads to a wrong mass. `suggestPeakWidth()` estimates
it from the data, as UniDec's automatic peak width does, and checks
whether the estimate can be trusted. It only suggests:
[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md)
never uses the result unless you pass it on.

## Usage

``` r
suggestPeakWidth(object, param, ...)

# S4 method for class 'Spectra,UniDecParam'
suggestPeakWidth(object, param, preprocess = TRUE, ...)

# S4 method for class 'matrix,UniDecParam'
suggestPeakWidth(object, param, ...)

# S4 method for class 'data.frame,UniDecParam'
suggestPeakWidth(object, param, ...)
```

## Arguments

- object:

  a [Spectra::Spectra](https://rdrr.io/pkg/Spectra/man/Spectra.html)
  object with profile data, or one spectrum as a matrix or data frame
  with columns `mz` and `intensity`, as for
  [`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md).

- param:

  a
  [UniDecParam](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md);
  only its preprocessing settings are used.

- ...:

  for the matrix and data frame methods: passed to the `Spectra` method,
  where a further argument gives a warning.

- preprocess:

  `logical(1)`, run UniDec's preprocessing (default `TRUE`). Use `FALSE`
  for spectra that are already preprocessed.

## Value

A
[S4Vectors::DataFrame](https://rdrr.io/pkg/S4Vectors/man/DataFrame-class.html)
with one row per spectrum: - `spectrumIndex`: index of the spectrum in
`object`; - `peakWidth`, `peakShape`: the suggestion, in the form that
[`UniDecParam()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
takes, or `NA`; - `status`: see section *Status*; - `mz`: m/z of the
tallest peak; - `rSquared`: R squared of the fit to that peak; -
`medianWidth`, `minWidth`, `maxWidth`: widths of the tall peaks at half
height.

## Details

Each spectrum is preprocessed with the settings in `param`. Then:

1.  The autocorrelation of the spectrum (how well it matches a shifted
    copy of itself) gives the distance between neighbouring peaks, and
    with it a window around the tallest peak.

2.  The three peak shapes of UniDec, each on a constant background, are
    fitted to the tallest peak by least squares. The shape with the
    smallest error is suggested, with its full width at half maximum. If
    none fits well (R squared below 0.9), which happens when the window
    reaches into the neighbouring peaks, the fit is repeated with half
    the window. UniDec has no such second try.

3.  As a check that UniDec does not make, the width of every peak of at
    least a quarter of the maximum is read at half its height.

## Status

- `"ok"`: the fit describes the tallest peak, and the tall peaks have
  similar widths.

- `"poorFit"`: the fit has an R squared below 0.9 or was not possible
  (fewer than six data points). The usual reasons are overlapping peaks
  and noise; smoothing (`smoothWidth`) can help.

- `"widthsDiffer"`: the widest tall peak is more than three times as
  wide as the narrowest, so the tallest peak does not speak for the
  others. UniDec uses one width for the whole spectrum; crop it with
  `mzRange` to the peaks of interest, or start from `medianWidth`.

- `"noPeak"`: no peak was found.

Unless the status is `"ok"`, `peakWidth` and `peakShape` are `NA` and a
warning is given. `medianWidth` is then a starting value to try.

A width that fits a single peak is not always the best one for the
deconvolution, and a higher
[`rSquared()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
does not prove a better width, because narrow peaks can fit almost any
spectrum. Compare the masses and their DScores over a few widths.

## References

Marty MT, Baldwin AJ, Marklund EG, Hochberg GKA, Benesch JLP, Robinson
CV (2015). Bayesian deconvolution of mass and ion mobility spectra: from
binary interactions to polydisperse ensembles. *Analytical Chemistry*,
87(8), 4370-4376.
[doi:10.1021/acs.analchem.5b00140](https://doi.org/10.1021/acs.analchem.5b00140)

## See also

[`presetUniDecParam()`](https://infinity-a11y.github.io/unidecr/dev/reference/presetUniDecParam.md)
for starting settings.

## Examples

``` r
file <- system.file("extdata", "groel.txt", package = "unidecr")
raw <- read.delim(file, skip = 7)
p <- UniDecParam(mzRange = c(10600, 13100), backgroundWidth = 100)
s <- suggestPeakWidth(raw, p)
s
#> DataFrame with 1 row and 9 columns
#>   spectrumIndex peakWidth   peakShape      status        mz  rSquared
#>       <integer> <numeric> <character> <character> <numeric> <numeric>
#> 1             1   10.4577    gaussian          ok   11781.3  0.998614
#>   medianWidth  minWidth  maxWidth
#>     <numeric> <numeric> <numeric>
#> 1      10.674   10.0473   11.2114

## Check the suggestion, then pass it on
p <- UniDecParam(mzRange = c(10600, 13100), backgroundWidth = 100,
    chargeRange = c(50, 90), massRange = c(1e5, 2e6),
    massBinSize = 100, peakWindow = 50000,
    peakWidth = s$peakWidth, peakShape = s$peakShape)
massPeaks(deconvoluteUniDec(raw, p))[, c("mass", "dScore")]
#> DataFrame with 1 row and 2 columns
#>        mass    dScore
#>   <numeric> <numeric>
#> 1    801000  0.968947
```
