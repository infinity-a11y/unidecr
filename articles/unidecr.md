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

Building from source requires the single-precision FFTW library; see the
`INSTALL` file shipped with the package.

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

[`deconvolute()`](https://infinity-a11y.github.io/unidecr/reference/deconvolute.md)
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
[`readUniDecConfig()`](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)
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
    ##  Other settings at UniDec's defaults are not shown.

Here the m/z range is cropped to the GroEL signal, background
subtraction is on (`backgroundWidth`), charges 60 to 75 are considered
and the mass axis has 100 Da bins.
[`deconvolute()`](https://infinity-a11y.github.io/unidecr/reference/deconvolute.md)
runs the whole workflow.

``` r

res <- deconvolute(sp, p)
res
```

    ## UniDecResult with 1 spectrum
    ##  Charges 60 to 75, masses 10000 to 5000000 Da
    ##  Peaks: 1
    ##  UniScore: 0.977
    ##  unidecr 0.99.24, UniDec development commit b70e46a, fftw-3.3.10-sse2-avx

A matrix or data frame with columns `mz` and `intensity` (or any two
columns, in that order) also works and counts as one spectrum:
`deconvolute(raw, p)` gives the same result.

The result holds one deconvolution per input spectrum.
[`massPeaks()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
returns the picked peaks of all spectra as one table.

``` r

massPeaks(res)
```

    ## DataFrame with 1 row and 12 columns
    ##   spectrumIndex      mass    height      fwhm   fwhmLow  fwhmHigh   badFwhm
    ##       <integer> <numeric> <numeric> <numeric> <numeric> <numeric> <logical>
    ## 1             1    801000       100       800    800600    801400     FALSE
    ##      dScore    uScore    mScore   csScore    fScore
    ##   <numeric> <numeric> <numeric> <numeric> <numeric>
    ## 1   0.97657  0.999503  0.977056         1         1

The mass of GroEL comes out at about 801 kDa, with a DScore close to 1.
[`plotUniDec()`](https://infinity-a11y.github.io/unidecr/reference/plotUniDec.md)
shows the preprocessed spectrum with UniDec’s fit, the mass distribution
and the charge states that make up each mass.

``` r

plotUniDec(res)
```

![](unidecr_files/figure-html/overview-1.png)

## Choosing the settings

[`UniDecParam()`](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)
creates the settings directly. Everyday settings have descriptive names,
such as `mzRange`, `chargeRange`, `massRange`, `massBinSize` and
`peakWidth`, and ranges are given as `c(lower, upper)`. Settings that
only experts change keep UniDec’s keyword in camelCase, such as `zzSig`
or `suppressionTopN`. The help page
[`?UniDecParam`](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)
describes every setting and lists the UniDec keyword of each, so
settings from the UniDec GUI translate one to one. Settings that are not
given keep UniDec’s defaults.

``` r

p2 <- UniDecParam(mzRange = c(10600, 13100), backgroundWidth = 100,
    chargeRange = c(50, 90), massRange = c(1e5, 2e6), massBinSize = 100,
    peakWidth = 5, peakWindow = 50000)
res2 <- deconvolute(sp, p2)
massPeaks(res2)[, c("mass", "height", "dScore")]
```

    ## DataFrame with 1 row and 3 columns
    ##        mass    height    dScore
    ##   <numeric> <numeric> <numeric>
    ## 1    801000       100  0.972043

The peak width (`peakWidth`, the width of a single charge state peak in
m/z) matters. The GroEL peaks are several m/z wide; with UniDec’s
default of 0.85 the deconvolution assigns the signal to a wrong mass,
and the scores drop. Low DScores and UniScores are the signal to check
the settings.

``` r

res2b <- deconvolute(sp, UniDecParam(mzRange = c(10600, 13100),
    backgroundWidth = 100, chargeRange = c(50, 90),
    massRange = c(1e5, 2e6), massBinSize = 100, peakWindow = 50000))
massPeaks(res2b)[, c("mass", "dScore")]
```

    ## DataFrame with 1 row and 2 columns
    ##        mass    dScore
    ##   <numeric> <numeric>
    ## 1    789300  0.694146

``` r

uniScore(res2b)
```

    ## [1] 0.6941462

Besides UniDec’s own methods, the smoothing, background subtraction and
peak picking can use methods from
*[MsCoreUtils](https://bioconductor.org/packages/3.25/MsCoreUtils)*,
chosen with `smoothMethod`, `backgroundMethod` and `peakMethod`.

## Working with Spectra

Each spectrum of a `Spectra` object is deconvolved on its own. To
deconvolve the sum of several scans, combine them first (see [Several
samples](#samples)).

The results come back as `Spectra` too.
[`processedSpectra()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
gives the preprocessed spectra and
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) UniDec’s fit;
both are m/z spectra.
[`massSpectra()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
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

    ##       mz intensity fwhm    dScore    uScore    mScore csScore fScore
    ## 1 801000       100  800 0.9765701 0.9995028 0.9770559       1      1

The input spectra stay as they were: `spectra(res)` returns them
unchanged.
[`uniScore()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
and
[`rSquared()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
give the fit statistics,
[`param()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
the settings used.

With many spectra, `keepGrids = FALSE` saves memory by dropping the
charge state grids; the charge state plots and
[`pickPeaks()`](https://rdrr.io/pkg/Spectra/man/addProcessing.html) then
cannot be used.

### Parallel processing

[`deconvolute()`](https://infinity-a11y.github.io/unidecr/reference/deconvolute.md)
uses one CPU core by default. To use more, set `cores`:

``` r

res <- deconvolute(sp, p, cores = 4)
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
its own memory (about 0.5 GB) and start-up time. Threads need no extra
memory, but only the deconvolution core runs in parallel. The split
follows timings on UniDec’s example spectra, with `N` spectra and
`cores = P`:

| Spectra                      | Split                             |
|------------------------------|-----------------------------------|
| `N >= P`                     | `P` workers, one thread each      |
| `P / 2 <= N < P`             | `P / 2` workers, two threads each |
| one spectrum, or `N < P / 2` | no workers, `P` threads           |

Without OpenMP, unidecr starts one worker per spectrum instead, up to
`P`, so a single spectrum runs on one core.

The results are the same with any split. Keep `cores` at or below the
number of physical cores. To choose the workers yourself, for example on
a cluster, pass a `BPPARAM`; each worker then gets `cores` divided by
the number of workers as threads.

On Windows, deconvolution is about three times slower than on Linux on
the same computer, because the FFTW library that comes with Rtools is
built without SIMD instructions (SSE/AVX). The results are the same.

## Several samples

A series of samples, such as a titration, is deconvolved in one call:
put one spectrum per sample into a `Spectra` and add what describes each
sample as spectra variables.
[`deconvolute()`](https://infinity-a11y.github.io/unidecr/reference/deconvolute.md)
runs every spectrum with the same settings, as UniDec’s batch mode
(MetaUniDec) does, and
[`massPeaks()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
lists the peaks with the sample information. Here the GroEL spectrum
stands in for two samples.

``` r

sps <- c(sp, sp)
sps$sample <- c("A", "B")
sps$ligand <- c(0, 10)
res <- deconvolute(sps, p)
massPeaks(res, spectraVariables = c("sample", "ligand"))[,
    c("sample", "ligand", "mass", "dScore")]
```

    ## DataFrame with 2 rows and 4 columns
    ##        sample    ligand      mass    dScore
    ##   <character> <numeric> <numeric> <numeric>
    ## 1           A         0    801000   0.97657
    ## 2           B        10    801000   0.97657

The spectra variables also appear in
[`massSpectra()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md).
Data held in an `MsExperiment` can be deconvolved the same way, with
`deconvolute(spectra(x), p)`.

Scans of the same sample are best summed first. If all scans have the
same m/z values,
[`combineSpectra()`](https://rdrr.io/pkg/Spectra/man/combineSpectra.html)
is enough. Often they differ slightly from scan to scan, for example in
time-of-flight data.
[`combineSpectra()`](https://rdrr.io/pkg/Spectra/man/combineSpectra.html)
then keeps nearly all data points of all scans, which makes the
deconvolution slow and can make the fit poor;
[`deconvolute()`](https://infinity-a11y.github.io/unidecr/reference/deconvolute.md)
stops if the spectrum becomes too dense. Interpolate such scans onto a
common m/z axis first, here that of the first scan:

``` r

scans <- c(sp, sp, sp)
scans$mz <- lapply(1:3, function(i) raw$Mass * (1 + (i - 2) * 1e-5))
scans$sample <- "A"

onAxis <- function(x, axis, ...)
    cbind(mz = axis, intensity = approx(x[, "mz"], x[, "intensity"],
        xout = axis, yleft = 0, yright = 0)$y)
scans <- addProcessing(scans, onAxis, axis = mz(scans)[[1L]])
summed <- combineSpectra(scans, f = scans$sample, intensityFun = sum)
massPeaks(deconvolute(summed, p))[, c("mass", "dScore")]
```

    ## DataFrame with 1 row and 2 columns
    ##        mass    dScore
    ##   <numeric> <numeric>
    ## 1    801000  0.976528

## Step by step

The preprocessing can be looked at before deconvolution.
[`preprocessUniDec()`](https://infinity-a11y.github.io/unidecr/reference/preprocessUniDec.md)
adds UniDec’s preprocessing to the processing queue of a `Spectra`; it
runs when the data are accessed. The preprocessed spectra are then
deconvolved with `preprocess = FALSE`, so the steps do not run twice.

``` r

pp <- preprocessUniDec(sp, p)
range(mz(pp)[[1L]])
```

    ## [1] 10664.68 13012.29

``` r

res <- deconvolute(pp, p, preprocess = FALSE)
```

Peaks can be picked again with other peak settings without running the
deconvolution again, which is fast. Only the peak settings may change;
[`readUniDecConfig()`](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)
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
UniDec, and the package tests compare against them.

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
    ##   Deconvolution Engine_. R package version 0.99.24,
    ##   <https://github.com/infinity-a11y/unidecr>.
    ## 
    ## To see these entries in BibTeX format, use 'print(<citation>,
    ## bibtex=TRUE)', 'toBibtex(.)', or set
    ## 'options(citation.bibtex.max=999)'.

## Session information

``` r

sessionInfo()
```

    ## R Under development (unstable) (2026-12-22 r91143)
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
    ## [1] Spectra_1.24.1      BiocParallel_1.48.1 S4Vectors_0.52.1   
    ## [4] BiocGenerics_0.60.1 generics_0.1.4      unidecr_0.99.24    
    ## [7] BiocStyle_2.42.0   
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] sass_0.5.0             MsCoreUtils_1.26.0     digest_0.6.39         
    ##  [4] evaluate_1.0.5         grid_4.7.0             RColorBrewer_1.1-3    
    ##  [7] bookdown_0.48          fastmap_1.2.0          jsonlite_2.1.0        
    ## [10] ProtGenerics_1.46.0    BiocManager_1.30.28    viridisLite_0.4.3     
    ## [13] scales_1.4.0           codetools_0.2-20       textshaping_1.1.0     
    ## [16] jquerylib_0.1.4        cli_3.6.6              rlang_1.3.0           
    ## [19] withr_3.0.3            cachem_1.1.0           yaml_2.3.12           
    ## [22] otel_0.3.0             tools_4.7.0            parallel_4.7.0        
    ## [25] ggplot2_4.0.5          vctrs_0.7.4            R6_2.6.1              
    ## [28] lifecycle_1.0.5        fs_2.1.0               IRanges_2.48.0        
    ## [31] clue_0.3-69            MASS_7.3-66            ragg_1.6.0            
    ## [34] cluster_2.1.8.3        desc_1.4.3             pkgdown_2.2.1         
    ## [37] bslib_0.12.0           gtable_0.3.6           glue_1.8.1            
    ## [40] data.table_1.18.6.1    Rcpp_1.1.2             systemfonts_1.3.6     
    ## [43] xfun_0.64              knitr_1.53             farver_2.1.2          
    ## [46] htmltools_0.5.9        labeling_0.4.3         rmarkdown_2.33        
    ## [49] compiler_4.7.0         S7_1.0.1               MetaboCoreUtils_1.22.0
