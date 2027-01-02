# Combine the scans of each sample into one spectrum

`combineScans()` sums (or averages) the scans of each sample in a
[Spectra::Spectra](https://rdrr.io/pkg/Spectra/man/Spectra.html) object,
so that
[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md)
gets one spectrum per sample. The scans do not need to share their m/z
values, as is the case for time-of-flight data whose m/z values change
from scan to scan or whose zero intensities were left out: every scan is
first put on a common m/z axis by linear interpolation, as UniDec does
for mzML files.

With `mzBinSize = 0` the axis has a constant resolution (the spacing
grows with m/z), the median resolution of the sample's scan with the
most data points, and a sample with a single scan keeps its data points.
A positive `mzBinSize` gives an even spacing at multiples of
`mzBinSize`. Fewer points make the deconvolution faster, but
interpolation only reads the scans at the points of the axis, so keep
`mzBinSize` well below the width of a peak.

To combine only a part of a run, select the scans first, for example
with
[`Spectra::filterRt()`](https://rdrr.io/pkg/ProtGenerics/man/protgenerics.html),
and remove scans of other functions, such as lock mass scans. Scans of
different MS levels or polarities in one sample are an error.

[`Spectra::combineSpectra()`](https://rdrr.io/pkg/Spectra/man/combineSpectra.html)
instead groups data points with similar m/z values. That suits
centroided data. With profile data whose m/z values shift by as much as
the distance between data points, the groups either stay separate or run
into each other.

## Usage

``` r
combineScans(
  object,
  f = dataOrigin(object),
  mzBinSize = 0,
  FUN = c("sum", "mean")
)
```

## Arguments

- object:

  a [Spectra::Spectra](https://rdrr.io/pkg/Spectra/man/Spectra.html)
  object with profile data.

- f:

  the sample of each scan: a `factor` or vector with one value per
  spectrum in `object`. By default the data origin, i.e. each file is
  one sample.

- mzBinSize:

  `numeric(1)`, spacing of the common m/z axis; 0 (default) takes it
  from the data.

- FUN:

  `character(1)`, `"sum"` (default, as UniDec) or `"mean"`, the sum
  divided by the number of scans of the sample, empty scans included.
  With UniDec's default normalisation both give the same deconvolution;
  they differ in the intensity scale.

## Value

A `Spectra` object in memory with one spectrum per sample, in the order
in which the samples first appear, or of the levels if `f` is a
`factor`. Spectra variables with one value for all scans of a sample are
kept; others, usually the retention time, are `NA` for that sample. List
variables that differ within any sample are left out. A sample without
any data points gives an empty spectrum.

## Details

Outside its m/z range a scan counts as zero. Between two data points it
is interpolated, however far apart they are. Files that leave out zero
intensities must therefore keep the zeros next to the signal. Scans
without at least two different m/z values add nothing; missing or
infinite values are an error, as in
[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md).

Processing steps queued on `object` are applied to each scan before the
scans are combined. Run
[`preprocessUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/preprocessUniDec.md)
after `combineScans()`, not before.

## See also

[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md)

## Examples

``` r
## Two samples with three scans each; the m/z axis shifts a little
## from scan to scan.
scan <- function(shift, mass) {
    mz <- seq(900, 2200, by = 0.5) + shift
    centres <- (mass + 10:20 * 1.007276467) / 10:20
    cbind(mz = mz, intensity = rowSums(sapply(centres, function(m)
        exp(-(mz - m)^2 / (2 * 1.5^2)))))
}
pk <- Map(scan, c(0, 0.1, 0.2, 0, 0.1, 0.2), rep(c(20000, 18000),
    each = 3))
sd <- S4Vectors::DataFrame(msLevel = rep(1L, 6), rtime = 1:6,
    sample = rep(c("A", "B"), each = 3))
sd$mz <- lapply(pk, function(x) x[, "mz"])
sd$intensity <- lapply(pk, function(x) x[, "intensity"])
sp <- Spectra::Spectra(sd)

sps <- combineScans(sp, f = sp$sample)
sps$sample
#> [1] "A" "B"

p <- UniDecParam(chargeRange = c(5, 30), massRange = c(10000, 30000))
massPeaks(deconvoluteUniDec(sps, p), spectraVariables = "sample")
#> DataFrame with 2 rows and 18 columns
#>   spectrumIndex      sample      mass    height      area  centroid avgCharge
#>       <integer> <character> <numeric> <numeric> <numeric> <numeric> <numeric>
#> 1             1           A     20000       100       100   19999.6   15.0460
#> 2             2           B     18000       100       100   18000.1   15.0507
#>    sdCharge    sdMass      fwhm   fwhmLow  fwhmHigh   badFwhm    dScore
#>   <numeric> <numeric> <numeric> <numeric> <numeric> <logical> <numeric>
#> 1   3.11137   2.80046        60     19970     20030     FALSE  0.826807
#> 2   3.15610   0.00000        60     17970     18030     FALSE  0.844801
#>      uScore    mScore   csScore    fScore
#>   <numeric> <numeric> <numeric> <numeric>
#> 1  0.964454  0.857419  0.999837         1
#> 2  0.995501  0.848619  1.000000         1

## Only a part of the run, on an even m/z axis:
part <- Spectra::filterRt(sp, c(2, 5))
combineScans(part, f = part$sample, mzBinSize = 0.25)
#> MSn data (Spectra) with 2 spectra in a MsBackendMemory backend:
#>     msLevel     rtime scanIndex
#>   <integer> <integer> <integer>
#> 1         1        NA        NA
#> 2         1        NA        NA
#>  ... 17 more variables/columns.
```
