# Package index

## Deconvolution

Run UniDec on spectra and hold its results.

- [`deconvolute()`](https://infinity-a11y.github.io/unidecr/reference/deconvolute.md)
  : Deconvolve spectra with UniDec
- [`processedSpectra()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
  [`massSpectra()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
  [`massPeaks()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
  [`uniScore()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
  [`rSquared()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
  [`param()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
  [`UniDecResult()`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
  [`length(`*`<UniDecResult>`*`)`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
  [`spectra(`*`<UniDecResult>`*`)`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
  [`` `[`( ``*`<UniDecResult>`*`)`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
  [`show(`*`<UniDecResult>`*`)`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
  [`fitted(`*`<UniDecResult>`*`)`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
  [`pickPeaks(`*`<UniDecResult>`*`)`](https://infinity-a11y.github.io/unidecr/reference/UniDecResult.md)
  : UniDec results
- [`preprocessUniDec()`](https://infinity-a11y.github.io/unidecr/reference/preprocessUniDec.md)
  : UniDec preprocessing as a Spectra processing step

## Plots

ggplot2 plots of UniDec results.

- [`plotUniDec()`](https://infinity-a11y.github.io/unidecr/reference/plotUniDec.md)
  [`plotFit()`](https://infinity-a11y.github.io/unidecr/reference/plotUniDec.md)
  [`plotMassSpectrum()`](https://infinity-a11y.github.io/unidecr/reference/plotUniDec.md)
  [`plotChargeStates()`](https://infinity-a11y.github.io/unidecr/reference/plotUniDec.md)
  [`plotMassPeaks()`](https://infinity-a11y.github.io/unidecr/reference/plotUniDec.md)
  : Plot UniDec results

## Parameters

Settings of the UniDec workflow and import and export of UniDec
configuration files.

- [`UniDecParam()`](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)
  [`show(`*`<UniDecParam>`*`)`](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)
  [`readUniDecConfig()`](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)
  [`writeUniDecConfig()`](https://infinity-a11y.github.io/unidecr/reference/UniDecParam.md)
  : Parameters of the UniDec workflow

## Toolchain checks

Functions that confirm the compiled code and the FFTW library were built
and linked correctly.

- [`fftwVersion()`](https://infinity-a11y.github.io/unidecr/reference/fftwVersion.md)
  : Version string of the linked FFTW library
