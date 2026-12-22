# unidecr <img src="man/figures/logo.png" align="right" height="200" alt="unidecr logo" />

> Development status: **alpha**. The 1D UniDec workflow
> (preprocessing, deconvolution, peak picking, scores and plots) works;
> the interface may still change.

`unidecr` provides an R interface, via Rcpp, to the C core of
[UniDec](https://github.com/michaelmarty/UniDec), a Bayesian
deconvolution engine for mass and ion mobility spectra. It works on
`Spectra` objects or plain m/z and intensity tables and is intended for
Bioconductor and for integration with the
[RforMassSpectrometry](https://www.rformassspectrometry.org/) ecosystem.

## Installation

Once the package is available on Bioconductor:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("unidecr")
```

Building from source requires the single-precision FFTW library; see
[INSTALL](https://github.com/infinity-a11y/unidecr/blob/main/INSTALL).

## Example

```r
library(unidecr)
file <- system.file("extdata", "groel.txt", package = "unidecr")
raw <- read.delim(file, skip = 7)
p <- readUniDecConfig(
    system.file("extdata", "groel_conf.dat", package = "unidecr"))
res <- deconvolute(raw, p)
massPeaks(res)
plotUniDec(res)
```

The vignette (`vignette("unidecr")`) walks through settings, `Spectra`
input, several samples and parallel processing.

## UniDec attribution

UniDec was developed by Michael T. Marty and colleagues. Its C sources
are vendored unmodified under `src/unidec/` and remain under their
original copyright and license.

## Citation

If you use `unidecr`, please cite the original UniDec publication:

> Marty MT, Baldwin AJ, Marklund EG, Hochberg GKA, Benesch JLP,
> Robinson CV (2015). Bayesian deconvolution of mass and ion mobility
> spectra: from binary interactions to polydisperse ensembles.
> *Analytical Chemistry*, 87(8), 4370-4376.
> [doi:10.1021/acs.analchem.5b00140](https://doi.org/10.1021/acs.analchem.5b00140)

In R: `citation("unidecr")`.

## License

GPL-3. Vendored UniDec sources keep their original (modified BSD)
license; see `inst/COPYRIGHTS`.
