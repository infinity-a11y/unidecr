# Plot charge-state ladders

A molecule of one mass appears in the m/z spectrum as a ladder of peaks,
one per charge state. `plotChargeLadder()` draws the preprocessed
spectrum of a
[UniDecResult](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
and marks on it the ladder of each picked mass peak, with one colour and
symbol per species and the charge of each peak.

The ladder of a mass *M* has a peak at (*M* + *z* \* `adductMass`) / *z*
for each charge *z*. Shown are the charges to which UniDec assigned at
least `threshold` times the intensity of the species' strongest charge,
as in UniDec's own plot of its peaks.

With `style = "comb"` each species has its own row above the spectrum,
with one tick per charge, which stays readable when the ladders of many
species overlap. With `style = "spectrum"` symbols sit on the spectrum
itself, as in UniDec.

Charge labels that would cover another label are left out; labels of
stronger peaks are kept first. A larger plot shows more of them. The m/z
axis shows all ladders and the signal above 5% of the maximum; use
[`ggplot2::coord_cartesian()`](https://ggplot2.tidyverse.org/reference/coord_cartesian.html)
on the returned plot to zoom in.

## Usage

``` r
plotChargeLadder(
  object,
  i = 1L,
  peaks = NULL,
  labels = NULL,
  threshold = 0.1,
  style = c("comb", "spectrum")
)
```

## Arguments

- object:

  a
  [UniDecResult](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md),
  made with `keepGrids = TRUE`.

- i:

  `integer(1)`, the spectrum to plot. Default 1.

- peaks:

  `NULL` or `integer`, the mass peaks whose ladders are drawn, as
  positions in the spectrum's peak table (the rows of
  `massPeaks(object[i])`). `NULL` (default) takes the highest peaks, at
  most six, and says so if the spectrum has more.

- labels:

  `NULL` or `character`, names of the species, one for each row of
  `massPeaks(object[i])`. `NA` and `NULL` (default) stand for the mass.

- threshold:

  `numeric(1)` from 0 to 1, the lowest intensity of a charge state to
  show, relative to the strongest charge state of its species. Default
  0.1.

- style:

  `character(1)`, `"comb"` (default) or `"spectrum"`; see above.

## Value

A `ggplot` object.

## See also

[`plotUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotUniDec.md),
[`plotStacked()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotStacked.md),
[`massPeaks()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)

## Examples

``` r
## A simulated mixture of a 20 kDa protein with and without a ligand
## of 800 Da.
mz <- seq(900, 2200, by = 0.5)
ladder <- function(mass) rowSums(sapply(10:20, function(z)
    exp(-(mz - mass / z - 1.007276467)^2 / (2 * 1.5^2))))
x <- cbind(mz = mz, intensity = ladder(20000) + 0.6 * ladder(20800))
## The threshold leaves out a small peak at half the mass, which
## fits the even charge states.
res <- deconvoluteUniDec(x, UniDecParam(chargeRange = c(5, 30),
    massRange = c(10000, 30000), peakThreshold = 0.2))

massPeaks(res)$mass
#> [1] 20000 20800
plotChargeLadder(res, labels = c("Protein", "Protein + ligand"))

plotChargeLadder(res, style = "spectrum")

```
