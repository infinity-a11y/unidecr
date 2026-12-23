## Code copied from: UniDec v.9.0.2 (Python, ported to R; license in
## inst/COPYRIGHTS). Assisted-by: Claude
##
## Starting settings of UniDec's "Presets" menu: default_low_res(),
## default_high_res() and default_nanodisc() of
## unidec/modules/unidecstructure.py, applied to UniDec's defaults. Only
## settings that differ from the defaults are listed.
.UNIDEC_PRESETS <- list(
    lowResNative = list(mzBinSize = 1, linFlag = 0L,
        chargeRange = c(1L, 100L), massRange = c(10000, 1000000),
        massBinSize = 100, peakWidth = 10,
        peakShape = "splitGaussianLorentzian", iterations = 50L),
    highResNative = list(massRange = c(1000, 500000), peakWidth = 1,
        iterations = 50L),
    nanodisc = list(chargeRange = c(1L, 30L),
        massRange = c(20000, 200000), peakWidth = 10, mOlig = 760,
        mSig = 1))

#' Starting settings for common kinds of data
#'
#' @description
#' `presetUniDecParam()` returns the settings of UniDec's *Presets* menu
#' as a [UniDecParam], a starting point for a first deconvolution. The
#' presets are:
#'
#' - `"lowResNative"`: native spectra with broad peaks, for example from
#'   a Q-TOF instrument. Charges 1 to 100, masses 10 kDa to 1 MDa in
#'   100 Da bins, a peak width of 10 with the split Gaussian/Lorentzian
#'   shape, and a linear m/z axis with a step of 1.
#' - `"highResNative"`: native spectra with narrow peaks, for example
#'   from an Orbitrap instrument. Charges 1 to 50, masses 1 to 500 kDa
#'   in 10 Da bins and a peak width of 1.
#' - `"nanodisc"`: lipoprotein nanodiscs. Charges 1 to 30, masses 20 to
#'   200 kDa in 10 Da bins, a peak width of 10, and smoothing between
#'   masses one lipid apart (`mOlig = 760`, the mass of POPC, with
#'   `mSig = 1`). For another lipid, set `mOlig` to its mass.
#'
#' All other settings keep the defaults of [UniDecParam()].
#'
#' @details
#' A preset knows nothing about the sample. Check at least that
#' `massRange` and `chargeRange` include the expected masses and
#' charges: GroEL (801 kDa), for example, lies outside those of
#' `"highResNative"`. Replace `peakWidth` by a width that fits the data;
#' [suggestPeakWidth()] helps to find one.
#'
#' @param preset `character(1)`, `"lowResNative"`, `"highResNative"` or
#'     `"nanodisc"`.
#'
#' @param ... settings of [UniDecParam()] that replace or add to those of
#'     the preset, for example `massRange = c(1e5, 1e6)`.
#'
#' @return A [UniDecParam].
#'
#' @seealso [UniDecParam()], [suggestPeakWidth()]
#'
#' @examples
#' presetUniDecParam("lowResNative")
#'
#' ## A nanodisc with DMPC (678 Da) instead of POPC
#' presetUniDecParam("nanodisc", mOlig = 678, peakWidth = 6)
#'
#' @export
presetUniDecParam <- function(preset, ...) {
    choices <- names(.UNIDEC_PRESETS)
    if (missing(preset) || !is.character(preset) ||
        length(preset) != 1L || !preset %in% choices)
        stop("'preset' must be one of ",
            paste0("\"", choices, "\"", collapse = ", "))
    args <- .UNIDEC_PRESETS[[preset]]
    overrides <- .namedSettings(...)
    args[names(overrides)] <- overrides
    do.call(UniDecParam, args)
}
