# Parameters of the UniDec workflow

`UniDecParam` holds every setting of a conventional (1D) UniDec run:
preprocessing of the spectrum, deconvolution and peak picking. Its
defaults are those of Python UniDec (version 9.0.2), so `UniDecParam()`
without arguments gives UniDec's default settings.

`readUniDecConfig()` reads a configuration file written by UniDec
(`_conf.dat`) into a `UniDecParam`, so that settings from a UniDec
session can be reused in R. Settings given in `...` replace those of the
file. A mass list (keyword `mfile`) and manual charge assignments
(`manualfile`) are not supported; a warning says when the file names
one, because the result then differs from UniDec's.

`writeUniDecConfig()` does the reverse: it writes a `UniDecParam` as a
UniDec configuration file, so that settings chosen in R can be opened in
UniDec (GUI or Python) or kept next to the data. The file holds every
UniDec keyword that unidecr sets. UniDec knows only its own methods, so
the method settings (`smoothMethod`, `backgroundMethod`, `peakMethod`
and the settings of the `"localMaxima"` peak method) are not written; a
warning says when a method other than `"unidec"` is set, because UniDec
would then give a different result. `smashList` is not written either,
because UniDec does not keep it in its configuration file.

Everyday settings have descriptive names. Settings that are rarely
changed keep the name of their UniDec keyword in camelCase (for example
`zzSig` for `zzsig`). The table in section *UniDec keywords* lists the
UniDec keyword of every setting.

## Usage

``` r
UniDecParam(
  mzRange = c(NA_real_, NA_real_),
  smashList = matrix(numeric(), 0L, 2L),
  detectorEffVa = 0,
  smoothWidth = 0,
  smoothMethod = "unidec",
  mzBinSize = 0,
  linFlag = 2L,
  backgroundType = 2L,
  backgroundWidth = 0,
  backgroundMethod = "unidec",
  reductionPercent = 0,
  normalizeData = TRUE,
  intensityThreshold = 0,
  chargeRange = c(1L, 50L),
  massRange = c(5000, 5e+05),
  massBinSize = 10,
  peakWidth = 0.85,
  peakShape = "gaussian",
  iterations = 100L,
  adductMass = 1.007276467,
  zzSig = 1,
  pSig = 1,
  beta = 0,
  mSig = 0,
  mOlig = 0,
  mtabSig = 0,
  zpsFn = 0L,
  suppressionTopN = 0,
  suppressionTopX = 0,
  suppressionPercent = 0,
  suppressionStartIt = 3,
  suppressionHarmonic = 0,
  suppressionSatellite = 0,
  aggressive = 0L,
  rawFlag = 0L,
  rescaleNewBlur = 1L,
  nativeZRange = c(-1000, 1000),
  poolFlag = 2L,
  noiseFlag = 0L,
  baselineFlag = 1L,
  orbiMode = 0L,
  filterWidth = 20,
  zeroLog = -12,
  variablePw = 0L,
  minRatio = 0,
  peakMethod = "unidec",
  peakWindow = 500,
  peakThreshold = 0.1,
  normThresh = 1,
  peakNorm = 1L,
  integrationRange = c(NA_real_, NA_real_),
  halfWindowSize = 2L,
  noise = "MAD",
  snr = 0,
  k = 0L
)

# S4 method for class 'UniDecParam'
show(object)

readUniDecConfig(file, ...)

writeUniDecConfig(object, file)
```

## Arguments

- mzRange, smashList, detectorEffVa, smoothWidth, smoothMethod:

  See section *Preprocessing*.

- mzBinSize, linFlag, backgroundType, backgroundWidth:

  See section *Preprocessing*.

- backgroundMethod, reductionPercent, normalizeData:

  See section *Preprocessing*.

- intensityThreshold:

  See section *Preprocessing*.

- chargeRange, massRange, massBinSize, peakWidth, peakShape:

  See section *Deconvolution*.

- iterations, adductMass, zzSig, pSig, beta, mSig, mOlig, mtabSig:

  See section *Deconvolution*.

- zpsFn, suppressionTopN, suppressionTopX, suppressionPercent:

  See section *Deconvolution*.

- suppressionStartIt, suppressionHarmonic, suppressionSatellite:

  See section *Deconvolution*.

- aggressive, rawFlag, rescaleNewBlur, nativeZRange, poolFlag:

  See section *Deconvolution*.

- noiseFlag, baselineFlag, orbiMode, filterWidth, zeroLog:

  See section *Deconvolution*.

- variablePw, minRatio:

  See section *Deconvolution*.

- peakMethod, peakWindow, peakThreshold, normThresh, peakNorm:

  See section *Peaks*.

- integrationRange, halfWindowSize, noise, snr, k:

  See section *Peaks*.

- object:

  a `UniDecParam`. For `writeUniDecConfig()`, the settings to write.

- file:

  `character(1)`, path to a UniDec configuration file (to read, or to
  write with `writeUniDecConfig()`; an existing file is replaced).

- ...:

  for `readUniDecConfig()`: settings of `UniDecParam()` that replace the
  values in the file, for example `peakThreshold = 0.05`.

## Value

`UniDecParam()` and `readUniDecConfig()` return a `UniDecParam` object.
`writeUniDecConfig()` returns `file`, invisibly.

## Preprocessing

Applied to the spectrum in this order, as in UniDec:

- `mzRange`: `numeric(2)`, the m/z range to keep. `NA` keeps the data up
  to that end. Default `c(NA, NA)`.

- `smashList`: two-column `numeric` matrix of m/z window centres and
  half-widths whose intensities are set to 0. Default: none.

- `detectorEffVa`: `numeric(1)`, acceleration voltage for the
  detector-efficiency correction of TOF data; 0 (default) switches it
  off.

- `smoothWidth`: `numeric(1)`, width of the smoothing; for the UniDec
  method the standard deviation of a Gaussian in data points, for the
  other methods the half window size in points (rounded; at least 2 for
  `"SavitzkyGolay"`). 0 (default) switches smoothing off.

- `smoothMethod`: `character(1)`, `"unidec"` (default, Gaussian filter
  as in UniDec), `"MovingAverage"`, `"WeightedMovingAverage"` or
  `"SavitzkyGolay"` (from
  [`MsCoreUtils::smooth()`](https://rdrr.io/pkg/MsCoreUtils/man/smooth.html)).

- `mzBinSize`: `numeric(1)`, bin size for putting the spectrum on a
  regular m/z axis; 0 (default) switches this off. In m/z units, except
  with `linFlag` 2 (the default), where it is the number of data points
  to merge.

- `linFlag`: `integer(1)`, how the m/z axis is made regular: 0 linear
  axis, 1 constant resolution, 2 (default) merge points without a new
  axis, 3 linear interpolation, 4 constant-resolution interpolation.

- `backgroundType`: `integer(1)`, UniDec's background subtraction type 0
  to 5 (default 2, a curved minimum filter).

- `backgroundWidth`: `numeric(1)`, width of the background subtraction;
  0 (default) switches it off. For the UniDec method its meaning depends
  on `backgroundType`; for `"SNIP"` it is the number of iterations, for
  `"TopHat"` and `"median"` the half window size in points (rounded);
  `"ConvexHull"` only needs it to be non-zero.

- `backgroundMethod`: `character(1)`, `"unidec"` (default) or a baseline
  method of
  [`MsCoreUtils::estimateBaseline()`](https://rdrr.io/pkg/MsCoreUtils/man/estimateBaseline.html):
  `"SNIP"`, `"TopHat"`, `"ConvexHull"`, `"median"`.

- `reductionPercent`: `numeric(1)`, set the lowest percentage of data
  points to 0; a negative value keeps only local maxima within that many
  points instead. Default 0.

- `normalizeData`: `logical(1)`, scale the spectrum to a maximum of 1.
  Default `TRUE`.

- `intensityThreshold`: `numeric(1)`, intensities below it are set to 0.
  Default 0.

## Deconvolution

- `chargeRange`: `integer(2)`, lowest and highest charge state. Default
  `c(1, 50)`. UniDec keeps only signal that is supported by neighbouring
  charge states, so give a range of several charges.

- `massRange`: `numeric(2)`, lowest and highest mass (Da). Default
  `c(5000, 500000)`.

- `massBinSize`: `numeric(1)`, mass bin size (Da). Default 10.

- `peakWidth`: `numeric(1)`, full width at half maximum of a peak in
  m/z. Default 0.85.
  [`suggestPeakWidth()`](https://infinity-a11y.github.io/unidecr/dev/reference/suggestPeakWidth.md)
  estimates it from the data.

- `peakShape`: `character(1)`, `"gaussian"` (default), `"lorentzian"` or
  `"splitGaussianLorentzian"`.

- `iterations`: `integer(1)`, maximum number of iterations. Default 100.

- `adductMass`: `numeric(1)`, mass of the charge carrier (Da). Default
  1.007276467 (a proton gained, positive mode). For negative mode, where
  ions have lost protons, set it to -1.007276467.
  [`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md)
  warns if its sign does not fit the polarity stored in the spectra; it
  never changes the sign itself.

Expert settings, with UniDec's defaults: `zzSig` (1, charge smoothing
width), `pSig` (1, point smoothing width), `beta` (0, softmax), `mSig`
(0, mass smoothing width), `mOlig` (0, mass smoothing spacing, for
example a subunit or lipid mass), `mtabSig` (0), `zpsFn` (0), the
artefact suppression settings `suppressionTopN` (0), `suppressionTopX`
(0), `suppressionPercent` (0), `suppressionStartIt` (3),
`suppressionHarmonic` (0) and `suppressionSatellite` (0), `aggressive`
(0), `rawFlag` (0, or 1), `rescaleNewBlur` (1), `nativeZRange`
(`c(-1000, 1000)`), `poolFlag` (2), `noiseFlag` (0), `baselineFlag` (1),
`orbiMode` (0), `filterWidth` (20), `zeroLog` (-12), `variablePw` (0,
the only value supported) and `minRatio` (0). See UniDec's documentation
for their meaning.

## Peaks

- `peakMethod`: `character(1)`, `"unidec"` (default, UniDec's peak
  detection) or `"localMaxima"` (the method of
  [`Spectra::pickPeaks()`](https://rdrr.io/pkg/Spectra/man/addProcessing.html),
  based on MsCoreUtils).

- `peakWindow`: `numeric(1)`, for the UniDec method the window (Da) in
  which a peak must be the highest point. Default 500.

- `peakThreshold`: `numeric(1)`, for the UniDec method the minimum peak
  height relative to the highest peak. Default 0.1. As in UniDec, a
  value above 1 (with `normThresh` 1) is a multiple of a noise level
  instead, the 90th percentile of the non-zero intensities.

- `normThresh` (1) and `peakNorm` (1): UniDec's peak normalisation
  settings; `peakNorm` scales heights and areas alike: 1 sets the
  largest to 100, 2 their sum to 100, 0 does not scale areas.

- `integrationRange`: `numeric(2)`, the masses over which the area of a
  peak is taken, relative to the peak's mass (Da), for example
  `c(-200, 200)`. `NA` (default) stands for `peakWindow` on that side,
  as in UniDec. Peaks closer together than the range share signal;
  choose a range that covers one peak only.

- `halfWindowSize` (`2L`), `noise` (`"MAD"` or `"SuperSmoother"`),
  `snr` (0) and `k` (`0L`): settings of the `"localMaxima"` method, as
  in
  [`Spectra::pickPeaks()`](https://rdrr.io/pkg/Spectra/man/addProcessing.html);
  ignored by the UniDec method.

## UniDec keywords

|                        |                                 |
|------------------------|---------------------------------|
| Setting                | UniDec keyword                  |
| `mzRange`              | `minmz`, `maxmz`                |
| `smashList`            | `smashlist` (with `smashflag`)  |
| `detectorEffVa`        | `detectoreffva`                 |
| `smoothWidth`          | `smooth`                        |
| `mzBinSize`            | `mzbins`                        |
| `linFlag`              | `linflag`                       |
| `backgroundType`       | `subtype`                       |
| `backgroundWidth`      | `subbuff`                       |
| `reductionPercent`     | `reductionpercent`              |
| `normalizeData`        | `datanorm`                      |
| `intensityThreshold`   | `intthresh`                     |
| `chargeRange`          | `startz`, `endz`                |
| `massRange`            | `masslb`, `massub`              |
| `massBinSize`          | `massbins`                      |
| `peakWidth`            | `mzsig`                         |
| `peakShape`            | `psfun` (0, 1, 2)               |
| `iterations`           | `numit`                         |
| `adductMass`           | `adductmass`                    |
| `zzSig`                | `zzsig`                         |
| `pSig`                 | `psig`                          |
| `beta`                 | `beta`                          |
| `mSig`                 | `msig`                          |
| `mOlig`                | `molig`                         |
| `mtabSig`              | `mtabsig`                       |
| `zpsFn`                | `psfunz` (older files: `zpsfn`) |
| `suppressionTopN`      | `suppression_topn`              |
| `suppressionTopX`      | `suppression_topx`              |
| `suppressionPercent`   | `suppression_percent`           |
| `suppressionStartIt`   | `suppression_startit`           |
| `suppressionHarmonic`  | `suppression_harmonic`          |
| `suppressionSatellite` | `suppression_satellite`         |
| `aggressive`           | `aggressive`                    |
| `rawFlag`              | `rawflag`                       |
| `rescaleNewBlur`       | `rescale_newblur`               |
| `nativeZRange`         | `nativezlb`, `nativezub`        |
| `poolFlag`             | `poolflag`                      |
| `noiseFlag`            | `noiseflag`                     |
| `baselineFlag`         | `baselineflag`                  |
| `orbiMode`             | `orbimode`                      |
| `filterWidth`          | `filterwidth`                   |
| `zeroLog`              | `zerolog`                       |
| `variablePw`           | `variablepw`                    |
| `minRatio`             | `minratio`                      |
| `peakWindow`           | `peakwindow`                    |
| `peakThreshold`        | `peakthresh`                    |
| `normThresh`           | `normthresh`                    |
| `peakNorm`             | `peaknorm`                      |
| `integrationRange`     | `integratelb`, `integrateub`    |

`smoothMethod`, `backgroundMethod`, `peakMethod`, `halfWindowSize`,
`noise`, `snr` and `k` have no UniDec keyword: they choose the
additional methods that unidecr offers.

Ion mobility, charge detection MS and isotope mode are not part of the
conventional 1D workflow; `readUniDecConfig()` stops if a file switches
them on. UniDec's output types "Fast Profile" and "Fast Centroid"
(`rawflag` 2 and 3), which MetaUniDec uses, are read as 0 and 1: the
mass distribution is the same, and `keepGrids` of
[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md)
sets whether the charge state grids are kept.

## References

Marty MT, Baldwin AJ, Marklund EG, Hochberg GKA, Benesch JLP, Robinson
CV (2015). Bayesian deconvolution of mass and ion mobility spectra: from
binary interactions to polydisperse ensembles. *Analytical Chemistry*,
87(8), 4370-4376.
[doi:10.1021/acs.analchem.5b00140](https://doi.org/10.1021/acs.analchem.5b00140)

## Examples

``` r
## UniDec's default settings
p <- UniDecParam()
p
#> Object of class "UniDecParam"
#>  Preprocessing:
#>   mzRange: NA, NA
#>   smoothWidth: 0
#>   mzBinSize: 0
#>   backgroundWidth: 0
#>   normalizeData: TRUE
#>  Deconvolution:
#>   chargeRange: 1, 50
#>   massRange: 5000, 500000
#>   massBinSize: 10
#>   peakWidth: 0.85
#>   peakShape: "gaussian"
#>   iterations: 100
#>  Peaks:
#>   peakMethod: "unidec"
#>   peakWindow: 500
#>   peakThreshold: 0.1
#>  Other settings at UniDec's defaults are not shown.

## A native MS run of a 800 kDa complex
p <- UniDecParam(chargeRange = c(50, 80), massRange = c(1e5, 1e6),
    massBinSize = 100, peakWidth = 5, backgroundWidth = 100)

## Settings from a UniDec configuration file
f <- tempfile(fileext = ".dat")
writeLines(c("startz 5", "endz 29", "massbins 10.0", "mzsig 6.0"), f)
readUniDecConfig(f)
#> Object of class "UniDecParam"
#>  Preprocessing:
#>   mzRange: NA, NA
#>   smoothWidth: 0
#>   mzBinSize: 0
#>   backgroundWidth: 0
#>   normalizeData: TRUE
#>  Deconvolution:
#>   chargeRange: 5, 29
#>   massRange: 5000, 500000
#>   massBinSize: 10
#>   peakWidth: 6
#>   peakShape: "gaussian"
#>   iterations: 100
#>  Peaks:
#>   peakMethod: "unidec"
#>   peakWindow: 500
#>   peakThreshold: 0.1
#>  Other settings at UniDec's defaults are not shown.

## The same, with a lower peak threshold
readUniDecConfig(f, peakThreshold = 0.05)
#> Object of class "UniDecParam"
#>  Preprocessing:
#>   mzRange: NA, NA
#>   smoothWidth: 0
#>   mzBinSize: 0
#>   backgroundWidth: 0
#>   normalizeData: TRUE
#>  Deconvolution:
#>   chargeRange: 5, 29
#>   massRange: 5000, 500000
#>   massBinSize: 10
#>   peakWidth: 6
#>   peakShape: "gaussian"
#>   iterations: 100
#>  Peaks:
#>   peakMethod: "unidec"
#>   peakWindow: 500
#>   peakThreshold: 0.05
#>  Other settings at UniDec's defaults are not shown.

## Settings chosen in R, written for UniDec and read back
p <- UniDecParam(chargeRange = c(50, 80), peakWidth = 5)
f2 <- tempfile(fileext = "_conf.dat")
writeUniDecConfig(p, f2)
head(readLines(f2))
#> [1] "imflag 0"      "cdmsflag 0"    "isotopemode 0" "isomode 0"    
#> [5] "doubledec 0"   "minmz "       
readUniDecConfig(f2)
#> Object of class "UniDecParam"
#>  Preprocessing:
#>   mzRange: NA, NA
#>   smoothWidth: 0
#>   mzBinSize: 0
#>   backgroundWidth: 0
#>   normalizeData: TRUE
#>  Deconvolution:
#>   chargeRange: 50, 80
#>   massRange: 5000, 500000
#>   massBinSize: 10
#>   peakWidth: 5
#>   peakShape: "gaussian"
#>   iterations: 100
#>  Peaks:
#>   peakMethod: "unidec"
#>   peakWindow: 500
#>   peakThreshold: 0.1
#>  Other settings at UniDec's defaults are not shown.
```
