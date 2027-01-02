# Deconvolving native and intact mass spectra with unidecr

## Introduction

In electrospray ionisation, large molecules such as intact proteins and
protein complexes pick up many charges. One molecule of mass *M* then
appears in the mass spectrum not once but as a series of peaks, one for
each charge state *z*, at m/z = (*M* + *z* × 1.007 Da) / *z*. To read
the mass from such a spectrum, the charge state series must be turned
back into a single peak on a mass axis. This is charge state
deconvolution.

UniDec (Marty et al. 2015) does this with a Bayesian algorithm that
assigns intensity to charge states iteratively and is robust for
heterogeneous samples.
*[unidecr](https://bioconductor.org/packages/3.25/unidecr)* runs
UniDec’s C engine in R and fits it into the Bioconductor mass
spectrometry infrastructure: spectra come in as
*[Spectra](https://bioconductor.org/packages/3.25/Spectra)* objects (or
plain m/z and intensity tables), all settings live in one parameter
object, and the results come back as `Spectra` objects and tables.

Spectra of native proteins, complexes and other large molecules often do
not resolve isotopes, so the charge states have to be inferred from the
spacing of the peaks. Bioconductor’s mass spectrometry packages cover
reading and processing spectra
(*[Spectra](https://bioconductor.org/packages/3.25/Spectra)*,
*[MsCoreUtils](https://bioconductor.org/packages/3.25/MsCoreUtils)*),
LC-MS feature detection
(*[xcms](https://bioconductor.org/packages/3.25/xcms)*) and the design
of top-down fragmentation experiments
(*[topdownr](https://bioconductor.org/packages/3.25/topdownr)*), but not
this step: topdownr, for example, expects spectra that other software
has already deconvolved.
*[unidecr](https://bioconductor.org/packages/3.25/unidecr)* adds it, so
that an analysis can stay in R from the raw spectrum to a table of
masses. Outside R, the same algorithm is available in
[UniDec](https://github.com/michaelmarty/UniDec) itself, a Python
program with a graphical interface, whose configuration files
*[unidecr](https://bioconductor.org/packages/3.25/unidecr)* reads and
writes.

The workflow has three parts, each as in UniDec:

1.  **Preprocessing**: crop the m/z range, subtract the background,
    normalise, and other optional steps.
2.  **Deconvolution**: UniDec’s core turns the m/z spectrum into a mass
    distribution and a fitted spectrum.
3.  **Peak picking and scoring**: peaks in the mass distribution, each
    with a DScore that rates how well it is supported, and a UniScore
    for the whole spectrum.

## Installation

``` r

if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("unidecr")
```

## A first deconvolution

The package ships UniDec’s example spectrum of GroEL, a chaperonin
complex of 14 subunits measured by native MS on an Orbitrap, together
with the UniDec settings for it. The spectrum is a text file with m/z
and intensity columns after a short header.

``` r

library(unidecr)
library(Spectra)
file <- system.file("extdata", "groel.txt", package = "unidecr")
raw <- read.delim(file, skip = 7)
head(raw)
```

    ##       Mass Intensity
    ## 1 1979.739         0
    ## 2 1979.906         0
    ## 3 1980.073         0
    ## 4 1980.240         0
    ## 5 2326.155         0
    ## 6 2326.368         0

[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md)
works on `Spectra` objects, Bioconductor’s class for mass spectra. mzML
files can be read straight into one; here it is built from the table.

``` r

sd <- S4Vectors::DataFrame(msLevel = 1L, rtime = 30)
sd$mz <- list(raw$Mass)
sd$intensity <- list(raw$Intensity)
sp <- Spectra(sd)
sp
```

    ## MSn data (Spectra) with 1 spectra in a MsBackendMemory backend:
    ##     msLevel     rtime scanIndex
    ##   <integer> <numeric> <integer>
    ## 1         1        30        NA
    ##  ... 16 more variables/columns.

UniDec stores its settings in a configuration file.
[`readUniDecConfig()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
reads it into a `UniDecParam` object, the single object that holds every
setting of the workflow. Its `show()` method lists the settings that are
commonly changed, plus any that differ from UniDec’s defaults.

``` r

conf <- system.file("extdata", "groel_conf.dat", package = "unidecr")
p <- readUniDecConfig(conf)
p
```

    ## Object of class "UniDecParam"
    ##  Preprocessing:
    ##   mzRange: 10663.85521, 13054.44903
    ##   smoothWidth: 0
    ##   mzBinSize: 0
    ##   backgroundWidth: 100
    ##   normalizeData: TRUE
    ##  Deconvolution:
    ##   chargeRange: 60, 75
    ##   massRange: 10000, 5000000
    ##   massBinSize: 100
    ##   peakWidth: 0
    ##   peakShape: "gaussian"
    ##   iterations: 50
    ##   pSig: 0
    ##   beta: 50
    ##   nativeZRange: -100, 100
    ##   filterWidth: 0
    ##  Peaks:
    ##   peakMethod: "unidec"
    ##   peakWindow: 50000
    ##   peakThreshold: 0.1
    ##   integrationRange: -1000, 1000
    ##  Other settings at UniDec's defaults are not shown.

Here the m/z range is cropped to the GroEL signal, background
subtraction is on (`backgroundWidth`), charges 60 to 75 are considered
and the mass axis has 100 Da bins.
[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md)
runs the whole workflow.

``` r

res <- deconvoluteUniDec(sp, p)
res
```

    ## UniDecResult with 1 spectrum
    ##  Charges 60 to 75, masses 10000 to 5000000 Da
    ##  Peaks: 1
    ##  UniScore: 0.977
    ##  unidecr 0.99.28, UniDec development commit b70e46a

A matrix or data frame with columns `mz` and `intensity` (or any two
columns, in that order) also works and counts as one spectrum:
`deconvoluteUniDec(raw, p)` gives the same result.

The result holds one deconvolution per input spectrum.
[`massPeaks()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
returns the picked peaks of all spectra as one table.

``` r

massPeaks(res)
```

    ## DataFrame with 1 row and 17 columns
    ##   spectrumIndex      mass    height      area  centroid avgCharge  sdCharge
    ##       <integer> <numeric> <numeric> <numeric> <numeric> <numeric> <numeric>
    ## 1             1    801000       100       100    800999   67.9339   1.43799
    ##      sdMass      fwhm   fwhmLow  fwhmHigh   badFwhm    dScore    uScore
    ##   <numeric> <numeric> <numeric> <numeric> <logical> <numeric> <numeric>
    ## 1         0       800    800600    801400     FALSE   0.97657  0.999503
    ##      mScore   csScore    fScore
    ##   <numeric> <numeric> <numeric>
    ## 1  0.977056         1         1

The mass of GroEL comes out at about 801 kDa, with a DScore close to 1.
Besides the mass (`mass`, the highest point of the peak) and the height,
the table gives:

- `area`, the area of the peak, which compares peaks of different width
  better than the height does. The setting `integrationRange` sets the
  masses it covers. Heights and areas are relative; the largest is 100.
- `centroid`, the centre of gravity of the peak.
- `avgCharge` and `sdCharge`, the average charge state and its spread.
- `sdMass`, how far the charge states disagree about the mass. Every
  charge state gives its own estimate of the mass, so a large spread is
  a sign that the settings or the assignment are wrong.

[`?UniDecResult`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
describes all columns.

[`plotUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotUniDec.md)
shows the preprocessed spectrum with UniDec’s fit, the mass distribution
and the charge states that make up each mass.

``` r

plotUniDec(res)
```

![](unidecr_files/figure-html/overview-1.png)

Each panel is also available on its own, to restyle or combine:
[`plotFit()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotUniDec.md),
[`plotMassSpectrum()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotUniDec.md)
and
[`plotChargeStates()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotUniDec.md).

[`plotChargeLadder()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotChargeLadder.md)
shows which peaks of the m/z spectrum belong to a mass: each mass has a
ladder with one tick per charge state. A strong peak without a tick, or
a ladder that skips every second peak, is a sign that the settings need
another look. Names for the species can be given with `labels`.

``` r

plotChargeLadder(res, labels = "GroEL 14-mer")
```

![](unidecr_files/figure-html/ladder-1.png)

## Choosing the settings

[`UniDecParam()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
creates the settings directly. Everyday settings have descriptive names,
such as `mzRange`, `chargeRange`, `massRange`, `massBinSize` and
`peakWidth`, and ranges are given as `c(lower, upper)`. Settings that
only experts change keep UniDec’s keyword in camelCase, such as `zzSig`
or `suppressionTopN`. The help page
[`?UniDecParam`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
describes every setting and lists the UniDec keyword of each, so
settings from the UniDec GUI translate one to one. Settings that are not
given keep UniDec’s defaults.

``` r

p2 <- UniDecParam(mzRange = c(10600, 13100), backgroundWidth = 100,
    chargeRange = c(50, 90), massRange = c(1e5, 2e6), massBinSize = 100,
    peakWidth = 5, peakWindow = 50000)
res2 <- deconvoluteUniDec(sp, p2)
massPeaks(res2)[, c("mass", "height", "dScore")]
```

    ## DataFrame with 1 row and 3 columns
    ##        mass    height    dScore
    ##   <numeric> <numeric> <numeric>
    ## 1    801000       100  0.972037

The peak width (`peakWidth`, the width of a single charge state peak in
m/z) matters. The GroEL peaks are several m/z wide; with UniDec’s
default of 0.85 the deconvolution assigns the signal to a wrong mass,
the charge states disagree about it (`sdMass`), and the scores drop. Low
DScores and UniScores are the signal to check the settings.

``` r

res2b <- deconvoluteUniDec(sp, UniDecParam(mzRange = c(10600, 13100),
    backgroundWidth = 100, chargeRange = c(50, 90),
    massRange = c(1e5, 2e6), massBinSize = 100, peakWindow = 50000))
massPeaks(res2b)[, c("mass", "sdMass", "dScore")]
```

    ## DataFrame with 1 row and 3 columns
    ##        mass    sdMass    dScore
    ##   <numeric> <numeric> <numeric>
    ## 1    789300   81.3076  0.694146

``` r

uniScore(res2b)
```

    ## [1] 0.6941457

[`suggestPeakWidth()`](https://infinity-a11y.github.io/unidecr/dev/reference/suggestPeakWidth.md)
estimates the width and the peak shape from the tallest peak, as
UniDec’s automatic peak width does. It also checks the estimate:
`rSquared` tells how well the peak could be fitted, and `medianWidth`,
`minWidth` and `maxWidth` are the widths of all tall peaks, read at half
height.

``` r

s <- suggestPeakWidth(sp, p2)
s
```

    ## DataFrame with 1 row and 9 columns
    ##   spectrumIndex peakWidth   peakShape      status        mz  rSquared
    ##       <integer> <numeric> <character> <character> <numeric> <numeric>
    ## 1             1   10.4577    gaussian          ok   11781.3  0.998614
    ##   medianWidth  minWidth  maxWidth
    ##     <numeric> <numeric> <numeric>
    ## 1      10.674   10.0473   11.2114

If the `status` is not `"ok"`, there is no suggestion, only a warning
and the measured widths. This happens, for example, when a spectrum
holds both narrow and broad peaks: UniDec uses one width for the whole
spectrum, so one of them has to be chosen. A suggestion is used only
when it is passed on:

``` r

res2c <- deconvoluteUniDec(sp, UniDecParam(mzRange = c(10600, 13100),
    backgroundWidth = 100, chargeRange = c(50, 90),
    massRange = c(1e5, 2e6), massBinSize = 100, peakWindow = 50000,
    peakWidth = s$peakWidth, peakShape = s$peakShape))
massPeaks(res2c)[, c("mass", "dScore")]
```

    ## DataFrame with 1 row and 2 columns
    ##        mass    dScore
    ##   <numeric> <numeric>
    ## 1    801000  0.968947

For a new kind of sample,
[`presetUniDecParam()`](https://infinity-a11y.github.io/unidecr/dev/reference/presetUniDecParam.md)
gives UniDec’s starting settings for low-resolution native
(`"lowResNative"`), high-resolution native (`"highResNative"`) and
nanodisc (`"nanodisc"`) spectra. Further arguments replace settings of
the preset. The mass and charge ranges must fit the sample; the 801 kDa
of GroEL, for example, lie outside the range of `"highResNative"`.

``` r

presetUniDecParam("highResNative", massRange = c(1e5, 2e6),
    chargeRange = c(50, 90))
```

    ## Object of class "UniDecParam"
    ##  Preprocessing:
    ##   mzRange: NA, NA
    ##   smoothWidth: 0
    ##   mzBinSize: 0
    ##   backgroundWidth: 0
    ##   normalizeData: TRUE
    ##  Deconvolution:
    ##   chargeRange: 50, 90
    ##   massRange: 100000, 2000000
    ##   massBinSize: 10
    ##   peakWidth: 1
    ##   peakShape: "gaussian"
    ##   iterations: 50
    ##  Peaks:
    ##   peakMethod: "unidec"
    ##   peakWindow: 500
    ##   peakThreshold: 0.1
    ##  Other settings at UniDec's defaults are not shown.

In negative mode, ions have lost protons instead of gaining them. Set
`adductMass = -1.007276467` for such spectra; with the default, every
mass comes out about 2 Da per charge too low.
[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md)
warns if the spectra variable `polarity` does not fit the sign of
`adductMass`. Text files carry no polarity, so nothing can be checked
for them.

[`writeUniDecConfig()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
writes the settings to a UniDec configuration file, to open them in
UniDec or to keep them next to the data:

``` r

f <- tempfile(fileext = "_conf.dat")
writeUniDecConfig(p2, f)
readUniDecConfig(f)
```

    ## Object of class "UniDecParam"
    ##  Preprocessing:
    ##   mzRange: 10600, 13100
    ##   smoothWidth: 0
    ##   mzBinSize: 0
    ##   backgroundWidth: 100
    ##   normalizeData: TRUE
    ##  Deconvolution:
    ##   chargeRange: 50, 90
    ##   massRange: 100000, 2000000
    ##   massBinSize: 100
    ##   peakWidth: 5
    ##   peakShape: "gaussian"
    ##   iterations: 100
    ##  Peaks:
    ##   peakMethod: "unidec"
    ##   peakWindow: 50000
    ##   peakThreshold: 0.1
    ##  Other settings at UniDec's defaults are not shown.

Besides UniDec’s own methods, the smoothing, background subtraction and
peak picking can use methods from
*[MsCoreUtils](https://bioconductor.org/packages/3.25/MsCoreUtils)*,
chosen with `smoothMethod`, `backgroundMethod` and `peakMethod`.

## Naming the peaks

A mass becomes useful once it is clear what it belongs to.
[`matchSpecies()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchSpecies.md)
compares the peaks with the masses that are expected from the building
blocks of the sample, given as a table with the mass of each block and
the smallest and largest number of copies. It is a port of UniDec’s
*Mass and Oligomer Tools*. The GroEL subunit has a mass of about 57.2
kDa; here up to 16 copies are allowed.

``` r

species <- data.frame(name = "GroEL", mass = 57200, min = 1, max = 16)
res <- matchSpecies(res, species, tolerance = 1000)
massPeaks(res)[, c("mass", "species", "matchError", "nMatches")]
```

    ## DataFrame with 1 row and 4 columns
    ##        mass     species matchError  nMatches
    ##   <numeric> <character>  <numeric> <integer>
    ## 1    801000  14 x GroEL        200         1

The peak is the complex of 14 subunits. `matchError` is the measured
minus the expected mass in Da; native complexes are often somewhat
heavier than expected, because water and salt stay attached. With
several building blocks, such as subunits, ligands and lipids, all their
combinations are tried and the closest one gives the label. `nMatches`
counts how many combinations lie within the tolerance. With a value
above 1, the mass alone does not decide between them; the argument
`prefer` then sets whether the closest mass, the fewest copies or the
order of the table gives the label.

[`matchShifts()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchShifts.md)
works without knowing the molecule: it looks up the distances between
peaks in a table of known mass shifts. These masses are the first peaks
of UniDec’s example of a lipid nanodisc, which holds a varying number of
POPC lipids. The mass of POPC comes from UniDec’s table of common masses
and shifts, which the package includes as an example file. Select only
the entries that make sense for the sample: a long list explains almost
every distance by chance.

``` r

file <- system.file("extdata", "mass_table.csv", package = "unidecr")
masses <- read.csv(file, header = FALSE,
    col.names = c("name", "mass", "type"))
shifts <- masses[masses$name == "POPC", ]
matchShifts(c(100550, 101310, 102070, 102830, 103590), shifts,
    tolerance = 15)[, c("massFrom", "massTo", "shift", "shiftError")]
```

    ## DataFrame with 4 rows and 4 columns
    ##    massFrom    massTo       shift shiftError
    ##   <numeric> <numeric> <character>  <numeric>
    ## 1    100550    101310        POPC     -0.076
    ## 2    101310    102070        POPC     -0.076
    ## 3    102070    102830        POPC     -0.076
    ## 4    102830    103590        POPC     -0.076

## Working with Spectra

Each spectrum of a `Spectra` object is deconvolved on its own. To
deconvolve the sum of several scans, combine them first with
[`combineScans()`](https://infinity-a11y.github.io/unidecr/dev/reference/combineScans.md)
(see [Several scans per sample](#scans)).

The results come back as `Spectra` too.
[`processedSpectra()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
gives the preprocessed spectra and
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) UniDec’s fit;
both are m/z spectra.
[`massSpectra()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
gives the deconvolved mass distributions: **their `mz` values are masses
in Da**, so use them only with functions that do not assume m/z, such as
plotting or export. `massSpectra(res, type = "peaks")` gives the picked
peaks as centroided spectra, with the peak scores as peaks variables.
The spectra variables of the input, here the retention time, are carried
over.

``` r

ms <- massSpectra(res)
ms$rtime
```

    ## [1] 30

``` r

ms$uniScore
```

    ## [1] 0.9765701

``` r

pk <- massSpectra(res, type = "peaks")
peaksData(pk, columns = peaksVariables(pk))[[1L]]
```

    ##       mz intensity area centroid avgCharge sdCharge sdMass fwhm    dScore
    ## 1 801000       100  100 800999.5  67.93387 1.437989      0  800 0.9765701
    ##      uScore    mScore csScore fScore
    ## 1 0.9995028 0.9770559       1      1

The input spectra stay as they were: `spectra(res)` returns them
unchanged.
[`uniScore()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
and
[`rSquared()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
give the fit statistics,
[`param()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
the settings used.

A spectrum that cannot be deconvolved, such as an empty one, does not
stop the others. It keeps its place in the result, a warning reports it,
and
[`failures()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
gives its error message (`NA` for the others).
`res[is.na(failures(res))]` keeps the spectra that worked.

With many spectra, `keepGrids = FALSE` saves memory by dropping the
charge state grids; the charge state plots and
[`pickPeaks()`](https://rdrr.io/pkg/Spectra/man/addProcessing.html) then
cannot be used.

### Parallel processing

[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md)
uses one CPU core by default. To use more, set `cores`:

``` r

res <- deconvoluteUniDec(sp, p, cores = 4)
```

unidecr then splits the cores between two kinds of parallel work:

- worker processes, which each deconvolve whole spectra
  ([`SnowParam()`](https://rdrr.io/pkg/BiocParallel/man/SnowParam-class.html)
  on Windows,
  [`MulticoreParam()`](https://rdrr.io/pkg/BiocParallel/man/MulticoreParam-class.html)
  elsewhere, from BiocParallel);
- threads (OpenMP), which share the deconvolution of one spectrum. They
  work where unidecr was built with OpenMP, which is not the case with
  Apple’s default compiler on macOS.

Workers scale better, but each one is a separate R process that needs
its own memory (about 0.5 GB) and start-up time. On Windows, starting
the workers takes several seconds, so they pay off only for large sets.
Threads need no extra memory, but only the deconvolution core runs in
parallel. The split follows timings on UniDec’s example spectra, with
`N` spectra and `cores = P`:

| System | Spectra | Split |
|----|----|----|
| Windows | `N >= 8 * P` | `P` workers, one thread each |
|  | `N < 8 * P` | no workers, `P` threads |
| Linux, macOS | `N >= P` | `P` workers, one thread each |
|  | `P / 2 <= N < P` | `P / 2` workers, two threads each |
|  | one spectrum, or `N < P / 2` | no workers, `P` threads |

Without OpenMP, unidecr starts one worker per spectrum instead, up to
`P`, so a single spectrum runs on one core.

The results are the same with any split. Keep `cores` at or below the
number of physical cores. To choose the workers yourself, for example on
a cluster, pass a `BPPARAM`; each worker then gets `cores` divided by
the number of workers as threads.

## Several samples

A series of samples, such as a titration, is deconvolved in one call:
put one spectrum per sample into a `Spectra` and add what describes each
sample as spectra variables.
[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md)
runs every spectrum with the same settings, as UniDec’s batch mode
(MetaUniDec) does, and
[`massPeaks()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
lists the peaks with the sample information. Here the GroEL spectrum
stands in for two samples.

``` r

sps <- c(sp, sp)
sps$sample <- c("A", "B")
sps$ligand <- c(0, 10)
res <- deconvoluteUniDec(sps, p)
massPeaks(res, spectraVariables = c("sample", "ligand"))[,
    c("sample", "ligand", "mass", "dScore")]
```

    ## DataFrame with 2 rows and 4 columns
    ##        sample    ligand      mass    dScore
    ##   <character> <numeric> <numeric> <numeric>
    ## 1           A         0    801000   0.97657
    ## 2           B        10    801000   0.97657

The spectra variables also appear in
[`massSpectra()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md).
Data held in an `MsExperiment` can be deconvolved the same way, with
`deconvoluteUniDec(spectra(x), p)`.

### Several scans per sample

An LC-MS run holds many scans of a sample.
[`combineScans()`](https://infinity-a11y.github.io/unidecr/dev/reference/combineScans.md)
sums them into one spectrum per sample, by default one per file. The m/z
values may differ from scan to scan, as they often do in time-of-flight
data: the scans are interpolated onto a common m/z axis first, as UniDec
does for mzML files. Here three scans of the GroEL spectrum with
slightly shifted m/z values stand in for a run.

``` r

run <- c(sp, sp, sp)
run$rtime <- c(30, 31, 32)
run$mz <- lapply(1:3, function(i) raw$Mass * (1 + (i - 2) * 1e-5))
run$sample <- "A"
summed <- combineScans(run, f = run$sample)
massPeaks(deconvoluteUniDec(summed, p))[, c("mass", "dScore")]
```

    ## DataFrame with 1 row and 2 columns
    ##        mass    dScore
    ##   <numeric> <numeric>
    ## 1    801000  0.976253

Choose the scans before combining them:
[`filterRt()`](https://rdrr.io/pkg/ProtGenerics/man/protgenerics.html)
keeps a retention time window, and scans that do not belong to the
sample, such as lock mass scans, have to be removed. With files, this
looks as follows:

``` r

run <- Spectra(files, source = MsBackendMzR())
run <- filterRt(filterMsLevel(run, 1L), c(35, 60))
res <- deconvoluteUniDec(combineScans(run), p)
```

`combineScans(mzBinSize = )` sets an even m/z spacing instead of the
resolution of the data. A coarser spacing makes the deconvolution
faster, but it has to stay well below the width of a peak.
[`Spectra::combineSpectra()`](https://rdrr.io/pkg/Spectra/man/combineSpectra.html)
is made for centroided data and does not suit profile scans: it groups
data points with similar m/z values, which fails when the scans are
shifted by as much as the distance between data points, and by default
it averages only the scans that have a data point at an m/z value.

### Comparing samples

[`massPeaks()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
picks the peaks of every spectrum on its own, so the masses can differ a
little between samples and weak peaks can be missing. To compare
samples,
[`quantify()`](https://infinity-a11y.github.io/unidecr/dev/reference/quantify.md)
sums the mass distributions of all samples, picks the peaks once on the
sum and reads each of them in every sample, as MetaUniDec does. Here a
simulated 20 kDa protein binds a ligand of 500 Da:

``` r

mz <- seq(900, 2200, by = 0.5)
chargeSeries <- function(mass) rowSums(sapply(10:20, function(z)
    exp(-(mz - (mass + z * 1.007276467) / z)^2 / (2 * 1.5^2))))
bound <- c(0, 0.2, 0.5, 0.8)
titration <- S4Vectors::DataFrame(msLevel = rep(1L, 4),
    ligand = c(0, 2, 8, 32))
titration$mz <- rep(list(mz), 4)
titration$intensity <- lapply(bound, function(b)
    (1 - b) * chargeSeries(20000) + b * chargeSeries(20500))
resT <- deconvoluteUniDec(Spectra(titration), UniDecParam(
    chargeRange = c(5, 30), massRange = c(15000, 25000),
    peakWindow = 200), keepGrids = FALSE)
se <- quantify(resT, normalize = "sampleSum")
colnames(se) <- paste(se$ligand, "uM")
round(SummarizedExperiment::assay(se, "height"), 2)
```

    ##       0 uM 2 uM 8 uM 32 uM
    ## 20000    1  0.8  0.5   0.2
    ## 20500    0  0.2  0.5   0.8

The result is a
*[SummarizedExperiment](https://bioconductor.org/packages/3.25/SummarizedExperiment)*
with a row per species and a column per sample. Its second assay,
`"area"`, holds the peak areas; `rowData()` describes the peaks and
`colData()` holds the spectra variables. With `normalize = "sampleSum"`
the values are the share of each species in its sample. UniDec’s
default, `"sampleMax"`, sets the largest species of each sample to 1 and
so hides its changes. A species that occurs in only a few samples can be
too small in the sum to be picked; `masses` reads the samples at masses
you expect instead, and `method = "localMax"` then takes the highest
point near each mass.

[`plotStacked()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotStacked.md)
draws the mass distributions of the series above each other, or the m/z
spectra with `type = "mz"`. The peak of the bound protein grows with the
ligand concentration:

``` r

plotStacked(resT, labels = paste(titration$ligand, "uM"))
```

![](unidecr_files/figure-html/stacked-1.png)

`plotMassPeaks(resT)` shows only the picked peaks of every sample, with
their heights and DScores.

## Exporting results

Every result can leave R as a common file. Which one to use depends on
what the next program needs:

| To get | Use | Format |
|----|----|----|
| the peaks with masses, scores and names | [`massPeaks()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md) | CSV |
| a table of species by sample | [`quantify()`](https://infinity-a11y.github.io/unidecr/dev/reference/quantify.md) | CSV, or the object itself in R |
| the mass distributions | [`massSpectra()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md) | mzML or text |
| the settings | [`writeUniDecConfig()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md) | UniDec configuration file |
| everything, to continue in R | the `UniDecResult` | RDS |

The examples use the titration from [Comparing samples](#compare) and
write to a temporary folder.

``` r

out <- tempfile("unidecr_")
dir.create(out)
```

### Tables of peaks and samples

[`massPeaks()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
and
[`quantify()`](https://infinity-a11y.github.io/unidecr/dev/reference/quantify.md)
give tables that
[`write.csv()`](https://rdrr.io/r/utils/write.table.html) can save for a
spreadsheet, a statistics program or a supplementary file. Name the
spectra variables that describe the samples in `spectraVariables`;
otherwise only the position of the spectrum (`spectrumIndex`) tells the
samples apart. If
[`matchSpecies()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchSpecies.md)
was run before, the names of the species are part of the table, with one
column per building block for the number of copies (`counts.protein`,
`counts.ligand`).

``` r

blocks <- data.frame(name = c("protein", "ligand"),
    mass = c(20000, 500), min = c(1, 0), max = c(1, 2))
resT <- matchSpecies(resT, blocks, tolerance = 5)
pks <- massPeaks(resT, spectraVariables = "ligand")
write.csv(pks, file.path(out, "peaks.csv"), row.names = FALSE)
read.csv(file.path(out, "peaks.csv"))[, c("ligand", "mass", "height",
    "species", "counts.protein", "counts.ligand")]
```

    ##   ligand  mass    height          species counts.protein counts.ligand
    ## 1      0 20000 100.00000          protein              1             0
    ## 2      2 20000 100.00000          protein              1             0
    ## 3      2 20500  24.97857 protein + ligand              1             1
    ## 4      8 20000  99.90876          protein              1             0
    ## 5      8 20500 100.00000 protein + ligand              1             1
    ## 6     32 20000  24.95574          protein              1             0
    ## 7     32 20500 100.00000 protein + ligand              1             1

For the table of species by sample, the values are in the assays
(`"height"` or `"area"`). The row names are the masses:

``` r

write.csv(SummarizedExperiment::assay(se, "area"),
    file.path(out, "areas.csv"))
```

Within R no file is needed. Packages that work on a
*[SummarizedExperiment](https://bioconductor.org/packages/3.25/SummarizedExperiment)*
take `se` as it is, and others take the matrix from `assay()`.

### Mass distributions

[`massSpectra()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
returns a `Spectra`, so the export of
*[Spectra](https://bioconductor.org/packages/3.25/Spectra)* applies.
With [`MsBackendMzR()`](https://rdrr.io/pkg/Spectra/man/MsBackend.html),
which needs the package
*[mzR](https://bioconductor.org/packages/3.25/mzR)*, it writes mzML, the
standard format that most mass spectrometry programs read. `file` names
one file per spectrum; spectra with the same file name go into one file.

``` r

ms <- massSpectra(resT)
export(ms, MsBackendMzR(),
    file = file.path(out, paste0("sample", seq_along(ms), "_mass.mzML")))
```

Two things to know about these files:

- mzML has no mass axis. The masses are stored as m/z values, and other
  programs label them so. Say in the file name that the file holds
  masses, and do not deconvolve it again.
- Only the spectrum and standard fields, such as the retention time and
  the polarity, are kept. Variables of your own (here `ligand`) and the
  scores are lost. With `type = "peaks"`, only the mass and height of
  the peaks are kept. Save the table of peaks as well.

Programs for plotting and curve fitting usually want two columns of
text, mass and intensity. This writes one such file per sample:

``` r

ms <- massSpectra(resT)
files <- file.path(out, paste0("ligand_", ms$ligand, "uM_mass.txt"))
for (i in seq_along(ms))
    write.table(peaksData(ms)[[i]], files[i], row.names = FALSE,
        col.names = FALSE)
basename(files)
```

    ## [1] "ligand_0uM_mass.txt"  "ligand_2uM_mass.txt"  "ligand_8uM_mass.txt" 
    ## [4] "ligand_32uM_mass.txt"

UniDec’s *Data Collector* reads these files too. Choose “Raw Data”
there, so that it takes the file as it is; the axis is labelled m/z but
shows masses.

### Settings, plots and the whole result

To repeat a run in UniDec, give it the original spectrum and the
settings written by
[`writeUniDecConfig()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
(see [Choosing the settings](#settings)). Keep this file with the
exported tables in any case: masses and scores mean little without the
settings behind them.

``` r

writeUniDecConfig(param(resT), file.path(out, "titration_conf.dat"))
```

All plots are ggplot2 objects, which
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
saves as PDF, PNG or SVG.

[`saveRDS()`](https://rdrr.io/r/base/readRDS.html) keeps the whole
result, with spectra, settings, peaks and scores, for later work in R:

``` r

saveRDS(resT, file.path(out, "titration.rds"))
identical(massPeaks(readRDS(file.path(out, "titration.rds"))),
    massPeaks(resT))
```

    ## [1] TRUE

If the input spectra were read from mzML files, the result only points
to these files, so keep them where they are. The deconvolved masses are
in the RDS file itself. RDS files are for work in progress; to archive
results or share them, also save the tables.

### Top-down software

Programs for top-down mass spectrometry cannot use these files as their
input, because they start from a different kind of data.
*[topdownr](https://bioconductor.org/packages/3.25/topdownr)* and
[TopPIC](https://toppic.sciencegateways.iu.edu/toppic-manual/) work from
deconvolved *fragment* spectra, in files of their own set-up (TopPIC’s
msalign format, for example).
*[unidecr](https://bioconductor.org/packages/3.25/unidecr)* gives the
masses of the *intact* molecules. The two meet in the table of masses: a
protein identified by top-down software can be a row in the table for
[`matchSpecies()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchSpecies.md),
which then finds it in the intact spectrum. Use its average mass there,
not the monoisotopic one, if the intact spectrum does not resolve
isotopes.

## Step by step

The preprocessing can be looked at before deconvolution.
[`preprocessUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/preprocessUniDec.md)
adds UniDec’s preprocessing to the processing queue of a `Spectra`; it
runs when the data are accessed. The preprocessed spectra are then
deconvolved with `preprocess = FALSE`, so the steps do not run twice.

``` r

pp <- preprocessUniDec(sp, p)
range(mz(pp)[[1L]])
```

    ## [1] 10664.68 13012.29

``` r

res <- deconvoluteUniDec(pp, p, preprocess = FALSE)
```

Peaks can be picked again with other peak settings without running the
deconvolution again, which is fast. Only the peak settings may change;
[`readUniDecConfig()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
takes changed settings as extra arguments. Here a much lower threshold
and a smaller window find no further peaks: the GroEL sample holds one
species.

``` r

p3 <- readUniDecConfig(conf, peakThreshold = 0.01, peakWindow = 5000)
res3 <- pickPeaks(res, p3)
massPeaks(res3)[, c("mass", "height", "dScore")]
```

    ## DataFrame with 1 row and 3 columns
    ##        mass    height    dScore
    ##   <numeric> <numeric> <numeric>
    ## 1    801000       100   0.97657

``` r

plotMassSpectrum(res3)
```

![](unidecr_files/figure-html/repick-1.png)

## Validation

*[unidecr](https://bioconductor.org/packages/3.25/unidecr)* is tested
for numerical agreement with Python UniDec of the same version on five
of UniDec’s example spectra (GroEL, GroEL with HCD, BSA, ADH and POPC
nanodiscs): every preprocessing step, the mass distribution and fit, the
peaks and their scores. The reference results are made by running Python
UniDec, with one rounding error in its C core corrected (see `NEWS`),
and the package tests compare against them.

## UniDec attribution and citation

UniDec was developed by Michael T. Marty and colleagues. Its C sources
are included under their original copyright and license. If you use
*[unidecr](https://bioconductor.org/packages/3.25/unidecr)*, please cite
the original UniDec publication:

Marty MT, Baldwin AJ, Marklund EG, Hochberg GKA, Benesch JLP, Robinson
CV (2015). Bayesian deconvolution of mass and ion mobility spectra: from
binary interactions to polydisperse ensembles. *Analytical Chemistry*,
87(8), 4370-4376. <https://doi.org/10.1021/acs.analchem.5b00140>

``` r

citation("unidecr")
```

    ## To cite the UniDec algorithm, please use:
    ## 
    ##   Marty M, Baldwin A, Marklund E, Hochberg G, Benesch J, Robinson C
    ##   (2015). "Bayesian Deconvolution of Mass and Ion Mobility Spectra:
    ##   From Binary Interactions to Polydisperse Ensembles." _Analytical
    ##   Chemistry_, *87*(8), 4370–4376. doi:10.1021/acs.analchem.5b00140
    ##   <https://doi.org/10.1021/acs.analchem.5b00140>.
    ## 
    ## To cite the unidecr package, please use:
    ## 
    ##   Freisleben M (2026). _unidecr: R Interface to the UniDec
    ##   Deconvolution Engine_. R package version 0.99.28,
    ##   <https://github.com/infinity-a11y/unidecr>.
    ## 
    ## To see these entries in BibTeX format, use 'print(<citation>,
    ## bibtex=TRUE)', 'toBibtex(.)', or set
    ## 'options(citation.bibtex.max=999)'.

## Session information

``` r

sessionInfo()
```

    ## R Under development (unstable) (2026-12-30 r91200)
    ## Platform: x86_64-pc-linux-gnu
    ## Running under: Ubuntu 26.04.1 LTS
    ## 
    ## Matrix products: default
    ## BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
    ## LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
    ## 
    ## locale:
    ##  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
    ##  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
    ##  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
    ## [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
    ## 
    ## time zone: UTC
    ## tzcode source: system (glibc)
    ## 
    ## attached base packages:
    ## [1] stats4    stats     graphics  grDevices utils     datasets  methods  
    ## [8] base     
    ## 
    ## other attached packages:
    ## [1] Spectra_1.24.1      BiocParallel_1.48.1 S4Vectors_0.52.2   
    ## [4] BiocGenerics_0.60.1 generics_0.1.4      unidecr_0.99.28    
    ## [7] BiocStyle_2.42.3   
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] SummarizedExperiment_1.44.1 gtable_0.3.6               
    ##  [3] xfun_0.64                   bslib_0.12.0               
    ##  [5] ggplot2_4.0.5               Biobase_2.74.1             
    ##  [7] lattice_0.23-1              vctrs_0.7.4                
    ##  [9] tools_4.7.0                 parallel_4.7.0             
    ## [11] cluster_2.1.8.3             Matrix_1.7-8               
    ## [13] data.table_1.18.6.1         RColorBrewer_1.1-3         
    ## [15] S7_1.0.1                    desc_1.4.3                 
    ## [17] lifecycle_1.0.5             compiler_4.7.0             
    ## [19] farver_2.1.2                textshaping_1.1.0          
    ## [21] Seqinfo_1.4.0               codetools_0.2-20           
    ## [23] clue_0.3-69                 htmltools_0.5.9            
    ## [25] sass_0.5.0                  yaml_2.3.12                
    ## [27] pkgdown_2.2.1               jquerylib_0.1.4            
    ## [29] MASS_7.3-66                 DelayedArray_0.40.1        
    ## [31] cachem_1.1.0                MetaboCoreUtils_1.22.0     
    ## [33] abind_1.4-8                 digest_0.6.39              
    ## [35] bookdown_0.48               labeling_0.4.3             
    ## [37] fastmap_1.2.0               grid_4.7.0                 
    ## [39] cli_3.6.6                   SparseArray_1.14.0         
    ## [41] S4Arrays_1.14.4             withr_3.0.3                
    ## [43] scales_1.4.0                rmarkdown_2.33             
    ## [45] XVector_0.54.0              matrixStats_1.6.0          
    ## [47] otel_0.3.0                  ragg_1.6.0                 
    ## [49] evaluate_1.0.5              knitr_1.53                 
    ## [51] GenomicRanges_1.66.0        IRanges_2.48.0             
    ## [53] viridisLite_0.4.3           rlang_1.3.0                
    ## [55] Rcpp_1.1.2                  glue_1.8.1                 
    ## [57] BiocManager_1.30.28         jsonlite_2.1.0             
    ## [59] R6_2.6.1                    MatrixGenerics_1.26.0      
    ## [61] systemfonts_1.3.6           fs_2.1.0                   
    ## [63] ProtGenerics_1.46.0         MsCoreUtils_1.26.0
