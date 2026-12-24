# Version string of the linked FFTW library

Returns the version string of the single-precision FFTW library
(`libfftw3f`) that unidecr was built against, as reported by FFTW's
`fftwf_version`. It exists to verify that FFTW was found and linked
correctly.

## Usage

``` r
fftwVersion()
```

## Value

A character vector of length one, e.g. `"fftw-3.3.10-sse2-avx"`.

## Examples

``` r
fftwVersion()
#> [1] "fftw-3.3.10-sse2-avx"
```
