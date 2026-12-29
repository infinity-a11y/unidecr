#' unidecr: R interface to the UniDec deconvolution engine
#'
#' `unidecr` provides an R interface to the C core of UniDec, a
#' Bayesian deconvolution engine for mass and ion mobility spectra. It
#' works on [Spectra::Spectra] objects or plain m/z and intensity tables
#' and integrates with the RforMassSpectrometry ecosystem.
#'
#' The main entry point is [deconvoluteUniDec()], which runs preprocessing,
#' deconvolution, peak picking and scoring with the settings in a
#' [UniDecParam] object and returns a [UniDecResult]. [plotUniDec()]
#' plots the results. See `vignette("unidecr")` for a worked example.
#'
#' Functions by step:
#'
#' - Before deconvolution: [combineScans()] sums the scans of each
#'   sample, [preprocessUniDec()] shows the preprocessing on its own.
#' - Settings: [UniDecParam()], [presetUniDecParam()],
#'   [suggestPeakWidth()], and [readUniDecConfig()] and
#'   [writeUniDecConfig()] for UniDec's configuration files.
#' - Results: [massPeaks()], [massSpectra()] and the other accessors of
#'   [UniDecResult].
#' - Interpretation: [matchSpecies()] names the peaks, [matchShifts()]
#'   explains the distances between them.
#' - Several samples: [quantify()][quantify,UniDecResult-method]
#'   compares species across samples.
#' - Plots: [plotUniDec()] and its single panels, [plotChargeLadder()],
#'   [plotStacked()].
#'
#' @section UniDec attribution:
#' UniDec was developed by Michael T. Marty and colleagues. Its C sources
#' are vendored under `src/unidec/`, unchanged except for a build flag
#' in `udcore.c` and `udcore.h` that leaves out FFTW, and remain under
#' their original copyright and license. If you use this package, please cite
#' the original UniDec publication (see `citation("unidecr")`):
#'
#' Marty MT, Baldwin AJ, Marklund EG, Hochberg GKA, Benesch JLP,
#' Robinson CV (2015). Bayesian deconvolution of mass and ion mobility
#' spectra: from binary interactions to polydisperse ensembles.
#' *Analytical Chemistry*, 87(8), 4370-4376.
#' \doi{10.1021/acs.analchem.5b00140}
#'
#' @keywords internal
#' @useDynLib unidecr, .registration = TRUE
#' @importFrom Rcpp sourceCpp
"_PACKAGE"
