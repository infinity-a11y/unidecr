# Deconvolve spectra with UniDec

`deconvolute()` runs UniDec's 1D workflow on each spectrum:
preprocessing, deconvolution of the charge states into a mass
distribution, peak picking and scoring. All settings come from a
[UniDecParam](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)
object. The result is a
[UniDecResult](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md).

Each spectrum is deconvolved on its own. To deconvolve the sum of
several scans, combine them first.
[`Spectra::combineSpectra()`](https://rdrr.io/pkg/Spectra/man/combineSpectra.html)
does this for scans with the same m/z values. If the values differ
slightly from scan to scan, as they often do in time-of-flight data, it
keeps nearly all data points of all scans, which makes the deconvolution
slow and can make the fit poor. Interpolate such scans onto a common m/z
axis first; the vignette shows how. Any processing steps queued on the
`Spectra` (for example with
[`Spectra::addProcessing()`](https://rdrr.io/pkg/ProtGenerics/man/processingQueue.html))
are applied before UniDec's own preprocessing.

The memory for the deconvolution grows with the square of the density of
the data points. `deconvolute()` stops if a spectrum would need more
than 4.3 GB for the peak shapes; merge data points with `mzBinSize` (see
[UniDecParam](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md))
in that case.

A numeric matrix or data frame with columns `mz` and `intensity` (or any
two columns, in that order) is treated as one spectrum.

## Usage

``` r
deconvolute(object, param, ...)

# S4 method for class 'Spectra,UniDecParam'
deconvolute(
  object,
  param,
  preprocess = TRUE,
  keepGrids = TRUE,
  cores = 1L,
  BPPARAM = NULL,
  ...
)

# S4 method for class 'matrix,UniDecParam'
deconvolute(object, param, ...)

# S4 method for class 'data.frame,UniDecParam'
deconvolute(object, param, ...)
```

## Arguments

- object:

  a [Spectra::Spectra](https://rdrr.io/pkg/Spectra/man/Spectra.html)
  object, or a numeric `matrix` or `data.frame` with columns `mz` and
  `intensity`. UniDec expects profile (not centroided) data with m/z in
  increasing order. Remove spectra without data points first, for
  example with
  [`Spectra::filterEmptySpectra()`](https://rdrr.io/pkg/ProtGenerics/man/protgenerics.html).

- param:

  a
  [UniDecParam](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)
  object with the settings.

- ...:

  ignored.

- preprocess:

  `logical(1)`, run UniDec's preprocessing (default `TRUE`). Set it to
  `FALSE` for spectra that were already preprocessed, for example with
  [`preprocessUniDec()`](https://infinity-a11y.github.io/unidecr/reference/preprocessUniDec.md);
  their m/z values must then be strictly increasing.

- keepGrids:

  `logical(1)`, keep the charge state grids (intensity per data point or
  mass and charge state) in the result. They are needed by
  [`plotChargeStates()`](https://infinity-a11y.github.io/unidecr/reference/plotUniDec.md),
  [`plotUniDec()`](https://infinity-a11y.github.io/unidecr/reference/plotUniDec.md)
  and `pickPeaks()` on the result. They are stored compressed and
  without loss, typically 0.05 to 5 MB per spectrum (UniDec's example
  spectra; the size grows with the number of data points, masses and
  charge states). `FALSE` drops them after the peaks are scored, which
  saves memory with hundreds of spectra. Default `TRUE`.

- cores:

  `integer(1)`, the number of CPU cores to use. Default `1L` (no
  parallel processing). With more than one core, unidecr splits them
  between worker processes, which deconvolve whole spectra, and threads,
  which share the work on one spectrum; see "Parallel processing" below.

- BPPARAM:

  `NULL` (default) or a
  [BiocParallel::BiocParallelParam](https://rdrr.io/pkg/BiocParallel/man/BiocParallelParam-class.html).
  With `NULL`, unidecr chooses the workers from `cores`. Give a
  `BPPARAM` to choose the workers yourself, for example on a cluster;
  each worker then gets `cores` divided by the number of workers as
  threads (at least one; always one without OpenMP).

## Value

A
[UniDecResult](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md).

## Parallel processing

unidecr can spread the work over several CPU cores in two ways. Worker
processes
([BiocParallel](https://rdrr.io/pkg/BiocParallel/man/BiocParallel-package.html))
each deconvolve whole spectra; they scale well, but each is a separate R
process that needs its own memory (about 0.5 GB) and start-up time (up
to about 1.5 s on Windows). Threads (OpenMP) share the deconvolution
core of one spectrum; they add no memory, but preprocessing, peak
picking and scoring stay on one thread. The results are the same in
every case.

`cores` sets how many cores to use in total, and unidecr splits them by
the number of spectra `N`, following timings on UniDec's example spectra
(Windows and Linux, 1 to 8 cores, 1 to 122 spectra):

- `cores = 1`: one spectrum after another, one thread;

- one spectrum, or `N < cores / 2`: no workers, `cores` threads;

- `cores / 2 <= N < cores`: `cores / 2` workers with two threads each;

- `N >= cores`: `cores` workers with one thread each.

Threads need a build of unidecr with OpenMP, which Apple's default
compiler on macOS does not support. Without it, every split has one
thread per worker, and unidecr starts one worker per spectrum, up to
`cores`; a single spectrum then runs on one core.

Workers are
[`BiocParallel::SnowParam()`](https://rdrr.io/pkg/BiocParallel/man/SnowParam-class.html)
on Windows and
[`BiocParallel::MulticoreParam()`](https://rdrr.io/pkg/BiocParallel/man/MulticoreParam-class.html)
elsewhere. The split used is stored in the result (slot `provenance`).
Keep `cores` at or below the number of physical cores;
[`parallel::detectCores()`](https://rdrr.io/r/parallel/detectCores.html)
counts logical ones. For hundreds of spectra, `keepGrids = FALSE` also
reduces the data the workers send back.

On Windows, the FFTW library that comes with Rtools is built without
SIMD instructions (SSE/AVX), so the deconvolution core runs about three
times slower than on Linux on the same computer (measured on one laptop:
4.4 s against 1.2 s for the BSA example spectrum). The results are the
same.

## References

Marty MT, Baldwin AJ, Marklund EG, Hochberg GKA, Benesch JLP, Robinson
CV (2015). Bayesian deconvolution of mass and ion mobility spectra: from
binary interactions to polydisperse ensembles. *Analytical Chemistry*
87(8), 4370-4376.
[doi:10.1021/acs.analchem.5b00140](https://doi.org/10.1021/acs.analchem.5b00140)

## See also

[`UniDecParam()`](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md),
[`readUniDecConfig()`](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md),
[UniDecResult](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)

## Examples

``` r
## A simulated spectrum of a 20 kDa protein with charges 10 to 20.
mz <- seq(900, 2200, by = 0.5)
centres <- (20000 + 10:20 * 1.007276467) / 10:20
intensity <- rowSums(sapply(centres, function(m)
    exp(-(mz - m)^2 / (2 * 1.5^2))))
x <- cbind(mz = mz, intensity = intensity)

p <- UniDecParam(chargeRange = c(5, 30), massRange = c(10000, 30000))
res <- deconvolute(x, p)
res
#> UniDecResult with 1 spectrum
#>  Charges 5 to 30, masses 10000 to 30000 Da
#>  Peaks: 1
#>  UniScore: 0.835
#>  unidecr 0.99.24, UniDec development commit b70e46a, fftw-3.3.10-sse2-avx
```
