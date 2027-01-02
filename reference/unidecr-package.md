# unidecr: R interface to the UniDec deconvolution engine

`unidecr` provides an R interface to the C core of UniDec, a Bayesian
deconvolution engine for mass and ion mobility spectra. It works on
[Spectra::Spectra](https://rdrr.io/pkg/Spectra/man/Spectra.html) objects
or plain m/z and intensity tables and integrates with the
RforMassSpectrometry ecosystem.

## Details

The main entry point is
[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/reference/deconvoluteUniDec.md),
which runs preprocessing, deconvolution, peak picking and scoring with
the settings in a
[UniDecParam](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)
object and returns a
[UniDecResult](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md).
[`plotUniDec()`](https://infinity-a11y.github.io/unidecr/reference/plotUniDec.md)
plots the results. See
[`vignette("unidecr")`](https://infinity-a11y.github.io/unidecr/articles/unidecr.md)
for a worked example.

## UniDec attribution

UniDec was developed by Michael T. Marty and colleagues. Its C sources
are vendored unmodified under `src/unidec/` and remain under their
original copyright and license. If you use this package, please cite the
original UniDec publication (see `citation("unidecr")`):

Marty MT, Baldwin AJ, Marklund EG, Hochberg GKA, Benesch JLP, Robinson
CV (2015). Bayesian deconvolution of mass and ion mobility spectra: from
binary interactions to polydisperse ensembles. *Analytical Chemistry*,
87(8), 4370-4376.
[doi:10.1021/acs.analchem.5b00140](https://doi.org/10.1021/acs.analchem.5b00140)

## See also

Useful links:

- <https://infinity-a11y.github.io/unidecr/>

- <https://github.com/infinity-a11y/unidecr>

- Report bugs at <https://github.com/infinity-a11y/unidecr/issues>

## Author

**Maintainer**: Marian Freisleben <marian-freisleben@outlook.com>
([ORCID](https://orcid.org/0009-0001-1149-2341))

Authors:

- Marian Freisleben <marian-freisleben@outlook.com>
  ([ORCID](https://orcid.org/0009-0001-1149-2341))

Other contributors:

- Michael T. Marty ([ORCID](https://orcid.org/0000-0001-8115-1772))
  \[copyright holder\]
