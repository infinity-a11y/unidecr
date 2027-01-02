# Quantify species across samples

`quantify()` compares the spectra of a
[UniDecResult](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md),
usually one per sample. It gives one table with a row per species and a
column per sample, as UniDec's batch mode (MetaUniDec) does:

1.  the mass distributions of all samples are summed;

2.  peaks are picked once, on the sum;

3.  the height of each peak is read in every sample.

It also measures the area of each peak in every sample, as
[`massPeaks()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
does.

So every sample is read at the same masses, also where its own peak
picking finds nothing. Give `masses` to read the samples at masses of
your own instead.

`quantify()` needs only the mass distributions, so it also works on
results made with `keepGrids = FALSE`.

## Usage

``` r
# S4 method for class 'UniDecResult'
quantify(
  object,
  masses = NULL,
  method = c("height", "localMax"),
  normalize = c("sampleMax", "sampleSum", "peakMax", "peakSum", "none"),
  window = 10,
  param = object@param,
  ...
)
```

## Arguments

- object:

  a
  [UniDecResult](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md).

- masses:

  `NULL` (default) to pick the peaks on the summed mass distribution, or
  a `numeric` with the masses (Da) to read. Names become the row names
  of the result. A mass outside `massRange` is an error.

- method:

  `character(1)`, how to read a peak in a sample: `"height"` (default)
  or `"localMax"`.

- normalize:

  `character(1)`: `"sampleMax"` (default), `"sampleSum"`, `"peakMax"`,
  `"peakSum"` or `"none"`.

- window:

  `numeric(1)`, for `method = "localMax"`: the masses (Da) to search on
  either side of a peak. Default 10, as in UniDec.

- param:

  a
  [UniDecParam](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
  whose peak settings are used to pick the peaks and to set the range of
  the areas; defaults to `param(object)`. All other settings must equal
  those of `param(object)`.

- ...:

  not used; a further argument gives a warning.

## Value

A
[SummarizedExperiment::SummarizedExperiment](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
with one row per species, by increasing mass, or in the order of
`masses`, and one column per spectrum:

- assays `height` and `area`: the heights and areas; `NA` for a spectrum
  whose deconvolution failed (see
  [UniDecResult](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)).

- `rowData`: the `mass`. For picked peaks also, measured on the sum, the
  `height` and `area` (scaled by `peakNorm`), the full width at half
  maximum (`fwhm`, `fwhmLow`, `fwhmHigh`, `badFwhm`, see
  [UniDecResult](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)),
  and `sdMassSamples`: how far the samples disagree about the mass (Da).
  It is the standard deviation of the mass at which each sample is
  largest within `peakWindow` of the peak, weighted by its intensity
  there (UniDec's replicate error). A larger neighbour within
  `peakWindow` inflates it.

- `colData`: the spectra variables of the input.

- `metadata`: `method`, `normalize`, `window` and `massSum`, the summed
  mass distribution, scaled to a maximum of 1 (or, with
  `normalizeData = FALSE`, to the largest intensity of any sample).

## Heights and areas

`method` sets how the height is read:

- `method = "height"` (UniDec's default): the intensity at the mass bin
  nearest to the peak.

- `method = "localMax"`: the largest intensity within `window` (Da) on
  either side of the peak. Both ends are rounded to the nearest mass
  bin, so choose a multiple of `massBinSize`. Use it if a species shifts
  a little between samples, and with `masses` calculated from a
  sequence, which rarely fall on the top of a peak. A window that
  reaches a neighbouring peak can return the height of that peak.

The area is the one of
[`massPeaks()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md):
it covers `integrationRange` of
[UniDecParam](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md),
by default `peakWindow` on either side of the peak, and does not depend
on `method`. It is not UniDec's "Area" extraction, which has a window
and a threshold of its own. Areas compare species of different peak
width better than heights do, but include every neighbour within the
range: for species closer than that, set `integrationRange` in `param`.

A species that is missing in a sample gets the intensity found there,
which is usually 0 or close to it, not `NA`. UniDec cuts each mass
distribution to the masses it found; beyond its ends the height is 0.

## Normalisation

Heights and areas are normalised separately.

- `normalize = "sampleMax"` (UniDec's default): the largest value of
  each sample is 1. The main species then reads 1 in every sample where
  it is the largest, so its own changes do not show.

- `normalize = "sampleSum"`: the values of each sample add up to 1: the
  share of each species, for example in a titration or a time course. It
  depends on which species are in the table.

- `normalize = "peakMax"`: the largest value of each species is 1.

- `normalize = "peakSum"`: the values of each species add up to 1.

- `normalize = "none"`: the heights and areas of the mass distributions.
  With the default `normalizeData = TRUE` each spectrum was scaled to a
  maximum of 1 before the deconvolution, so these are not absolute
  amounts either.

## Which species are found

Peaks are picked on the sum with the peak settings of `param`. A species
that occurs in few samples is small in the sum and can fall below
`peakThreshold`; lower the threshold or give its mass in `masses`. The
charge state grids are not needed, so `param` can change the peak
settings on every result.

## See also

[`massPeaks()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
for the peaks picked in each spectrum on its own, with their scores.

## Examples

``` r
## Three samples: a 20 kDa protein binds a 500 Da ligand.
mz <- seq(900, 2200, by = 0.5)
series <- function(mass) rowSums(sapply(10:20, function(z)
    exp(-(mz - (mass + z * 1.007276467) / z)^2 / (2 * 1.5^2))))
bound <- c(0, 0.3, 0.6)
sps <- S4Vectors::DataFrame(msLevel = rep(1L, 3), ligand = c(0, 5, 20))
sps$mz <- rep(list(mz), 3)
sps$intensity <- lapply(bound, function(b)
    (1 - b) * series(20000) + b * series(20500))
res <- deconvoluteUniDec(Spectra::Spectra(sps), UniDecParam(
    chargeRange = c(5, 30), massRange = c(15000, 25000),
    peakWindow = 200), keepGrids = FALSE)

se <- quantify(res, normalize = "sampleSum")
SummarizedExperiment::assay(se, "height")
#>       [,1]      [,2]      [,3]
#> 20000    1 0.7000184 0.3998718
#> 20500    0 0.2999816 0.6001282
SummarizedExperiment::assay(se, "area")
#>       [,1]      [,2]      [,3]
#> 20000    1 0.7021972 0.4020172
#> 20500    0 0.2978028 0.5979828
SummarizedExperiment::rowData(se)
#> DataFrame with 2 rows and 8 columns
#>            mass    height      area      fwhm   fwhmLow  fwhmHigh   badFwhm
#>       <numeric> <numeric> <numeric> <numeric> <numeric> <numeric> <logical>
#> 20000     20000   100.000  100.0000        60     19970     20030     FALSE
#> 20500     20500    53.628   53.1274        60     20470     20530     FALSE
#>       sdMassSamples
#>           <numeric>
#> 20000             0
#> 20500             0
se$ligand
#> [1]  0  5 20

## The same at known masses.
se <- quantify(res, masses = c(free = 20000, bound = 20500),
    method = "localMax", normalize = "sampleSum")
SummarizedExperiment::assay(se, "height")
#>       [,1]      [,2]      [,3]
#> free     1 0.7000184 0.3998718
#> bound    0 0.2999816 0.6001282
```
