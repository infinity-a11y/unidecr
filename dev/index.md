# unidecr

> Development status: the 1D UniDec workflow (preprocessing,
> deconvolution, peak picking, scores and plots) is complete and tested
> against Python UniDec. Until the first Bioconductor release the
> interface may still change.

`unidecr` provides an R interface, via Rcpp, to the C core of
[UniDec](https://github.com/michaelmarty/UniDec), a Bayesian
deconvolution engine for mass and ion mobility spectra. It works on
`Spectra` objects or plain m/z and intensity tables and is intended for
Bioconductor and for integration with the
[RforMassSpectrometry](https://www.rformassspectrometry.org/) ecosystem.

Documentation: [website](https://infinity-a11y.github.io/unidecr/) with
the function reference, and the
[vignette](https://infinity-a11y.github.io/unidecr/articles/unidecr.html).

## Installation

Once the package is available on Bioconductor:

``` r

if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("unidecr")
```

## Example

``` r

library(unidecr)
file <- system.file("extdata", "groel.txt", package = "unidecr")
raw <- read.delim(file, skip = 7)
p <- readUniDecConfig(
    system.file("extdata", "groel_conf.dat", package = "unidecr"))
res <- deconvoluteUniDec(raw, p)
massPeaks(res)
plotUniDec(res)
```

Around this core workflow, unidecr also:

- sums the scans of a sample
  ([`combineScans()`](https://infinity-a11y.github.io/unidecr/dev/reference/combineScans.md));
- helps to choose settings
  ([`presetUniDecParam()`](https://infinity-a11y.github.io/unidecr/dev/reference/presetUniDecParam.md),
  [`suggestPeakWidth()`](https://infinity-a11y.github.io/unidecr/dev/reference/suggestPeakWidth.md));
- names peaks and explains the distances between them
  ([`matchSpecies()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchSpecies.md),
  [`matchShifts()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchShifts.md));
- compares species across samples
  ([`quantify()`](https://infinity-a11y.github.io/unidecr/dev/reference/quantify.md));
- plots charge-state ladders and series of samples
  ([`plotChargeLadder()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotChargeLadder.md),
  [`plotStacked()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotStacked.md)).

Results can be saved as CSV tables, mzML or text files for other
programs. The vignette walks through all of this, and through parallel
processing. Read it
[online](https://infinity-a11y.github.io/unidecr/articles/unidecr.html)
or, if it was built with the installation, open it in R with
[`vignette("unidecr")`](https://infinity-a11y.github.io/unidecr/dev/articles/unidecr.md).

## UniDec attribution

UniDec was developed by Michael T. Marty and colleagues. Its C sources
are vendored under `src/unidec/`, unchanged except for a build flag in
`udcore.c` and `udcore.h` that leaves out FFTW, and remain under their
original copyright and license.

## Citation

If you use `unidecr`, please cite the original UniDec publication:

> Marty MT, Baldwin AJ, Marklund EG, Hochberg GKA, Benesch JLP, Robinson
> CV (2015). Bayesian deconvolution of mass and ion mobility spectra:
> from binary interactions to polydisperse ensembles. *Analytical
> Chemistry*, 87(8), 4370-4376.
> [doi:10.1021/acs.analchem.5b00140](https://doi.org/10.1021/acs.analchem.5b00140)

In R: `citation("unidecr")`.

## Provenance

The deconvolution core is UniDec’s own C code. The preprocessing, the
combination of scans, peak picking, scores and the comparison of samples
are ports of UniDec’s functions (Python, and C for the comparison) to R;
the files say which. unidecr’s own code was written with AI assistance
(Assisted-by: Claude) and is reviewed and tested by the maintainer.
Details are in `inst/COPYRIGHTS`.

## License

GPL-3. Vendored UniDec sources keep their original (modified BSD)
license; see `inst/COPYRIGHTS`.
