# Package index

## Deconvolution

Run UniDec on spectra and hold its results.

- [`deconvoluteUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/deconvoluteUniDec.md)
  : Deconvolve spectra with UniDec
- [`combineScans()`](https://infinity-a11y.github.io/unidecr/dev/reference/combineScans.md)
  : Combine the scans of each sample into one spectrum
- [`processedSpectra()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
  [`massSpectra()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
  [`massPeaks()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
  [`uniScore()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
  [`rSquared()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
  [`failures()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
  [`param()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
  [`UniDecResult()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
  [`length(`*`<UniDecResult>`*`)`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
  [`spectra(`*`<UniDecResult>`*`)`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
  [`` `[`( ``*`<UniDecResult>`*`,`*`<ANY>`*`,`*`<ANY>`*`,`*`<ANY>`*`)`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
  [`show(`*`<UniDecResult>`*`)`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
  [`fitted(`*`<UniDecResult>`*`)`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
  [`pickPeaks(`*`<UniDecResult>`*`)`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
  : UniDec results
- [`preprocessUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/preprocessUniDec.md)
  : UniDec preprocessing as a Spectra processing step

## Several samples

Compare species across samples.

- [`quantify(`*`<UniDecResult>`*`)`](https://infinity-a11y.github.io/unidecr/dev/reference/quantify.md)
  : Quantify species across samples

## Interpretation

Name the peaks and explain the distances between them.

- [`matchSpecies()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchSpecies.md)
  : Match masses to expected species
- [`matchShifts()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchShifts.md)
  : Match mass differences to known shifts

## Plots

ggplot2 plots of UniDec results.

- [`plotUniDec()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotUniDec.md)
  [`plotFit()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotUniDec.md)
  [`plotMassSpectrum()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotUniDec.md)
  [`plotChargeStates()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotUniDec.md)
  [`plotMassPeaks()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotUniDec.md)
  : Plot UniDec results
- [`plotChargeLadder()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotChargeLadder.md)
  : Plot charge-state ladders
- [`plotStacked()`](https://infinity-a11y.github.io/unidecr/dev/reference/plotStacked.md)
  : Plot a series of spectra stacked

## Parameters

Settings of the UniDec workflow, starting values, and import and export
of UniDec configuration files.

- [`UniDecParam()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
  [`show(`*`<UniDecParam>`*`)`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
  [`readUniDecConfig()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
  [`writeUniDecConfig()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecParam.md)
  : Parameters of the UniDec workflow
- [`presetUniDecParam()`](https://infinity-a11y.github.io/unidecr/dev/reference/presetUniDecParam.md)
  : Starting settings for common kinds of data
- [`suggestPeakWidth()`](https://infinity-a11y.github.io/unidecr/dev/reference/suggestPeakWidth.md)
  : Suggest a peak width and peak shape
