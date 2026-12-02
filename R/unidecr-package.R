#' unidecr: R interface to the UniDec deconvolution engine
#'
#' `unidecr` will provide an R interface to the C core of UniDec, a
#' Bayesian deconvolution engine for mass and ion mobility spectra. It is
#' intended to integrate with the RforMassSpectrometry ecosystem.
#'
#' This version is a skeleton. The only function, [unidecrVersion()],
#' exists to verify that the compiled-code toolchain works.
#'
#' @section UniDec attribution:
#' UniDec was developed by Michael T. Marty and colleagues. Its C sources
#' will be vendored unmodified under `src/unidec/` and remain under their
#' original copyright and license. If you use this package, please cite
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
