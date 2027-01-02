# Plot UniDec results

Plots of a
[UniDecResult](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md),
as `ggplot` objects that can be restyled and combined with the usual
ggplot2 functions.

- `plotUniDec()`: an overview of one spectrum in panels, one below the
  other. `panels` chooses them and their order: `"raw"`, the input
  spectrum before UniDec's preprocessing; `"fit"`, the preprocessed
  spectrum with UniDec's fit; `"mass"`, the mass distribution;
  `"charges"`, the charge states (intensity by mass and charge). The
  default shows `"fit"`, `"mass"` and `"charges"`, and leaves out
  `"charges"` with a message for results made with `keepGrids = FALSE`.

- `plotFit()`: the preprocessed spectrum (m/z) and the fit.

- `plotMassSpectrum()`: the mass distribution, with the picked peaks
  marked and labelled with their masses.

- `plotChargeStates()`: intensity by mass and charge state, from the
  mass-by-charge grid.

- `plotMassPeaks()`: the peaks of all spectra, one row per spectrum,
  point size by height and colour by DScore.

Mass axes show the range where the mass distribution is above 0.5% of
its maximum, with a margin; use
[`ggplot2::coord_cartesian()`](https://ggplot2.tidyverse.org/reference/coord_cartesian.html)
on the returned plot to show another range. The charge state panels need
the grids, so they fail on results made with `keepGrids = FALSE`.

## Usage

``` r
plotUniDec(object, i = 1L, panels = c("fit", "mass", "charges"))

plotFit(object, i = 1L)

plotMassSpectrum(object, i = 1L, peaks = TRUE)

plotChargeStates(object, i = 1L)

plotMassPeaks(object)
```

## Arguments

- object:

  a
  [UniDecResult](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md).

- i:

  `integer(1)`, the spectrum to plot. Default 1.

- panels:

  for `plotUniDec()`: `character`, the panels to show, in this order:
  any of `"raw"`, `"fit"`, `"mass"` and `"charges"`. Default
  `c("fit", "mass", "charges")`.

- peaks:

  `logical(1)`, mark and label the picked peaks. Default `TRUE`.

## Value

A `ggplot` object.

## See also

[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md),
[UniDecResult](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)

## Examples

``` r
mz <- seq(900, 2200, by = 0.5)
centres <- (20000 + 10:20 * 1.007276467) / 10:20
intensity <- rowSums(sapply(centres, function(m)
    exp(-(mz - m)^2 / (2 * 1.5^2))))
res <- deconvoluteUniDec(cbind(mz = mz, intensity = intensity),
    UniDecParam(chargeRange = c(5, 30), massRange = c(10000, 30000)))

plotUniDec(res)

plotUniDec(res, panels = c("raw", "fit", "mass"))

plotMassSpectrum(res)

plotFit(res)

plotChargeStates(res)

plotMassPeaks(res)

```
