# Plot a series of spectra stacked

Draws the spectra of a
[UniDecResult](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
above each other on one axis, for example a titration or a set of
conditions, so that shifts and new peaks can be compared by eye. The
first spectrum is at the top. The axis shows the range where any
spectrum is above 10% of its maximum; spectra without signal do not
widen it. A spectrum whose deconvolution failed keeps its place, without
a line. Use
[`ggplot2::coord_cartesian()`](https://ggplot2.tidyverse.org/reference/coord_cartesian.html)
on the returned plot to zoom in.

## Usage

``` r
plotStacked(object, type = c("mass", "mz"), labels = NULL, normalize = TRUE)
```

## Arguments

- object:

  a
  [UniDecResult](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md).

- type:

  `character(1)`, `"mass"` (default) for the mass distributions, `"mz"`
  for the preprocessed spectra.

- labels:

  `NULL` or `character`, names of the spectra: either the name of one
  spectra variable of the input (for example `"sample"`), or one label
  per spectrum. `NULL` (default) numbers the spectra.

- normalize:

  `logical(1)`, scale each spectrum to its own maximum (default `TRUE`).
  `FALSE` keeps the relative intensities between spectra; this has a
  meaning only for results made with `normalizeData = FALSE`.

## Value

A `ggplot` object.

## See also

[`plotMassPeaks()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotUniDec.md)
for the picked peaks of a series,
[`plotUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotUniDec.md),
[`plotChargeLadder()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotChargeLadder.md)

## Examples

``` r
## A simulated titration of a 20 kDa protein with an 800 Da ligand.
mz <- seq(900, 2200, by = 0.5)
ladder <- function(mass) rowSums(sapply(10:20, function(z)
    exp(-(mz - mass / z - 1.007276467)^2 / (2 * 1.5^2))))
bound <- c(0, 0.3, 0.7)
sps <- S4Vectors::DataFrame(msLevel = 1L,
    ligand = c("0 uM", "5 uM", "20 uM"))
sps$mz <- rep(list(mz), 3)
sps$intensity <- lapply(bound, function(b)
    (1 - b) * ladder(20000) + b * ladder(20800))
res <- deconvoluteUniDec(Spectra::Spectra(sps),
    UniDecParam(chargeRange = c(5, 30), massRange = c(10000, 30000)))

plotStacked(res, labels = "ligand")

plotStacked(res, type = "mz", labels = "ligand")

```
