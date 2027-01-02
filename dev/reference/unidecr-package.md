# unidecr: R interface to the UniDec deconvolution engine

`unidecr` provides an R interface to the C core of UniDec, a Bayesian
deconvolution engine for mass and ion mobility spectra. It works on
[Spectra::Spectra](https://rdrr.io/pkg/Spectra/man/Spectra.html) objects
or plain m/z and intensity tables and integrates with the
RforMassSpectrometry ecosystem.

## Details

The main entry point is
[`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md),
which runs preprocessing, deconvolution, peak picking and scoring with
the settings in a
[UniDecParam](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
object and returns a
[UniDecResult](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md).
[`plotUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotUniDec.md)
plots the results. See
[`vignette("unidecr")`](https://infinity-a11y.github.io/unidecr/dev/articles/unidecr.md)
for a worked example.

Functions by step:

- Before deconvolution:
  [`combineScans()`](https://infinity-a11y.github.io/unidecr/dev/reference/combineScans.md)
  sums the scans of each sample,
  [`preprocessUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/preprocessUniDec.md)
  shows the preprocessing on its own.

- Settings:
  [`UniDecParam()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md),
  [`presetUniDecParam()`](https://infinity-a11y.github.io/unidecr/dev/reference/presetUniDecParam.md),
  [`suggestPeakWidth()`](https://infinity-a11y.github.io/unidecr/dev/reference/suggestPeakWidth.md),
  and
  [`readUniDecConfig()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
  and
  [`writeUniDecConfig()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
  for UniDec's configuration files.

- Results:
  [`massPeaks()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md),
  [`massSpectra()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
  and the other accessors of
  [UniDecResult](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md).

- Interpretation:
  [`matchSpecies()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchSpecies.md)
  names the peaks,
  [`matchShifts()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchShifts.md)
  explains the distances between them.

- Several samples:
  [quantify()](https://infinity-a11y.github.io/unidecr/dev/reference/quantify.md)
  compares species across samples.

- Plots:
  [`plotUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotUniDec.md)
  and its single panels,
  [`plotChargeLadder()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotChargeLadder.md),
  [`plotStacked()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotStacked.md).

## UniDec attribution

UniDec was developed by Michael T. Marty and colleagues. Its C sources
are vendored under `src/unidec/`, unchanged except for a build flag in
`udcore.c` and `udcore.h` that leaves out FFTW, and remain under their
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
