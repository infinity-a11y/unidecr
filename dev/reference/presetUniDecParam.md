# Starting settings for common kinds of data

`presetUniDecParam()` returns the settings of UniDec's *Presets* menu as
a
[UniDecParam](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md),
a starting point for a first deconvolution. The presets are:

- `"lowResNative"`: native spectra with broad peaks, for example from a
  Q-TOF instrument. Charges 1 to 100, masses 10 kDa to 1 MDa in 100 Da
  bins, a peak width of 10 with the split Gaussian/Lorentzian shape, and
  a linear m/z axis with a step of 1.

- `"highResNative"`: native spectra with narrow peaks, for example from
  an Orbitrap instrument. Charges 1 to 50, masses 1 to 500 kDa in 10 Da
  bins and a peak width of 1.

- `"nanodisc"`: lipoprotein nanodiscs. Charges 1 to 30, masses 20 to 200
  kDa in 10 Da bins, a peak width of 10, and smoothing between masses
  one lipid apart (`mOlig = 760`, the mass of POPC, with `mSig = 1`).
  For another lipid, set `mOlig` to its mass.

All other settings keep the defaults of
[`UniDecParam()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md).

## Usage

``` r
presetUniDecParam(preset, ...)
```

## Arguments

- preset:

  `character(1)`, `"lowResNative"`, `"highResNative"` or `"nanodisc"`.

- ...:

  settings of
  [`UniDecParam()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
  that replace or add to those of the preset, for example
  `massRange = c(1e5, 1e6)`.

## Value

A
[UniDecParam](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md).

## Details

A preset knows nothing about the sample. Check at least that `massRange`
and `chargeRange` include the expected masses and charges: GroEL (801
kDa), for example, lies outside those of `"highResNative"`. Replace
`peakWidth` by a width that fits the data;
[`suggestPeakWidth()`](https://infinity-a11y.github.io/unidecr/dev/reference/suggestPeakWidth.md)
helps to find one.

## See also

[`UniDecParam()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md),
[`suggestPeakWidth()`](https://infinity-a11y.github.io/unidecr/dev/reference/suggestPeakWidth.md)

## Examples

``` r
presetUniDecParam("lowResNative")
#> Object of class "UniDecParam"
#>  Preprocessing:
#>   mzRange: NA, NA
#>   smoothWidth: 0
#>   mzBinSize: 1
#>   linFlag: 0
#>   backgroundWidth: 0
#>   normalizeData: TRUE
#>  Deconvolution:
#>   chargeRange: 1, 100
#>   massRange: 10000, 1000000
#>   massBinSize: 100
#>   peakWidth: 10
#>   peakShape: "splitGaussianLorentzian"
#>   iterations: 50
#>  Peaks:
#>   peakMethod: "unidec"
#>   peakWindow: 500
#>   peakThreshold: 0.1
#>  Other settings at UniDec's defaults are not shown.

## A nanodisc with DMPC (678 Da) instead of POPC
presetUniDecParam("nanodisc", mOlig = 678, peakWidth = 6)
#> Object of class "UniDecParam"
#>  Preprocessing:
#>   mzRange: NA, NA
#>   smoothWidth: 0
#>   mzBinSize: 0
#>   backgroundWidth: 0
#>   normalizeData: TRUE
#>  Deconvolution:
#>   chargeRange: 1, 30
#>   massRange: 20000, 200000
#>   massBinSize: 10
#>   peakWidth: 6
#>   peakShape: "gaussian"
#>   iterations: 100
#>   mSig: 1
#>   mOlig: 678
#>  Peaks:
#>   peakMethod: "unidec"
#>   peakWindow: 500
#>   peakThreshold: 0.1
#>  Other settings at UniDec's defaults are not shown.
```
