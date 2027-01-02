# UniDec preprocessing as a Spectra processing step

`preprocessUniDec()` adds UniDec's preprocessing to the processing queue
of a [Spectra::Spectra](https://rdrr.io/pkg/Spectra/man/Spectra.html)
object, with the preprocessing settings of a
[UniDecParam](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md):
cropping, smashing, detector-efficiency correction, smoothing, putting
the m/z axis on a regular grid, background subtraction, data reduction,
normalisation and the intensity threshold, in UniDec's order. Like every
queued step in Spectra, it runs only when the peaks data are accessed
(for example with `mz()`, `peaksData()` or `plotSpectra()`), so it is
cheap to add and easy to compare with the raw data.

[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md)
runs the same preprocessing itself. To deconvolve spectra that were
already preprocessed with `preprocessUniDec()`, use
`deconvoluteUniDec(object, param, preprocess = FALSE)`, otherwise the
steps would run twice.

Empty spectra stay empty. A spectrum without data points in `mzRange`
raises an error when its peaks data are accessed.

## Usage

``` r
preprocessUniDec(object, param, ...)

# S4 method for class 'Spectra,UniDecParam'
preprocessUniDec(object, param, ...)
```

## Arguments

- object:

  a [Spectra::Spectra](https://rdrr.io/pkg/Spectra/man/Spectra.html)
  object with profile data.

- param:

  a
  [UniDecParam](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md);
  only its preprocessing settings are used.

- ...:

  not used; a further argument gives a warning.

## Value

The `Spectra` object with the preprocessing added to its processing
queue.

## See also

[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md),
[`UniDecParam()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)

## Examples

``` r
mz <- seq(900, 2200, by = 0.5)
centres <- (20000 + 10:20 * 1.007276467) / 10:20
intensity <- 0.1 + rowSums(sapply(centres, function(m)
    exp(-(mz - m)^2 / (2 * 1.5^2))))
sd <- S4Vectors::DataFrame(msLevel = 1L)
sd$mz <- list(mz)
sd$intensity <- list(intensity)
sp <- Spectra::Spectra(sd)

p <- UniDecParam(mzRange = c(1000, 2100), backgroundWidth = 100,
    chargeRange = c(5, 30), massRange = c(10000, 30000))
pp <- preprocessUniDec(sp, p)
range(Spectra::mz(pp)[[1L]])
#> [1] 1000 2100
max(Spectra::intensity(pp)[[1L]])
#> [1] 1

res <- deconvoluteUniDec(pp, p, preprocess = FALSE)
massPeaks(res)$mass
#> [1] 20000
```
