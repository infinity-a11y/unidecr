# unidecr <img src="man/figures/logo.png" align="right" height="139" alt="unidecr logo" />

> Working name. Development status: **pre-alpha skeleton**. No
> deconvolution functionality yet.

`unidecr` will provide an R interface, via Rcpp, to the C core of
[UniDec](https://github.com/michaelmarty/UniDec), a Bayesian
deconvolution engine for mass and ion mobility spectra. It is intended
for Bioconductor and for integration with the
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
[INSTALL](INSTALL).

## UniDec attribution

UniDec was developed by Michael T. Marty and colleagues. Its C sources
will be vendored unmodified under `src/unidec/` and remain under their
original copyright and license. `unidecr` is not affiliated with or
endorsed by the UniDec authors.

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
