## Public, lazy UniDec preprocessing of Spectra.

#' UniDec preprocessing as a Spectra processing step
#'
#' @description
#' `preprocessUniDec()` adds UniDec's preprocessing to the processing
#' queue of a [Spectra::Spectra] object, with the preprocessing settings
#' of a [UniDecParam]: cropping, smashing, detector-efficiency
#' correction, smoothing, putting the m/z axis on a regular grid,
#' background subtraction, data reduction, normalisation and the
#' intensity threshold, in UniDec's order. Like every queued step in
#' Spectra, it runs only when the peaks data are accessed (for example
#' with `mz()`, `peaksData()` or `plotSpectra()`), so it is cheap to add
#' and easy to compare with the raw data.
#'
#' [deconvoluteUniDec()] runs the same preprocessing itself. To deconvolve
#' spectra that were already preprocessed with `preprocessUniDec()`, use
#' `deconvoluteUniDec(object, param, preprocess = FALSE)`, otherwise the steps
#' would run twice.
#'
#' Empty spectra stay empty. A spectrum without data points in
#' `mzRange` raises an error when its peaks data are accessed.
#'
#' @param object a [Spectra::Spectra] object with profile data.
#'
#' @param param a [UniDecParam]; only its preprocessing settings are
#'     used.
#'
#' @param ... not used; a further argument gives a warning.
#'
#' @return The `Spectra` object with the preprocessing added to its
#'     processing queue.
#'
#' @seealso [deconvoluteUniDec()], [UniDecParam()]
#'
#' @examples
#' mz <- seq(900, 2200, by = 0.5)
#' centres <- (20000 + 10:20 * 1.007276467) / 10:20
#' intensity <- 0.1 + rowSums(sapply(centres, function(m)
#'     exp(-(mz - m)^2 / (2 * 1.5^2))))
#' sd <- S4Vectors::DataFrame(msLevel = 1L)
#' sd$mz <- list(mz)
#' sd$intensity <- list(intensity)
#' sp <- Spectra::Spectra(sd)
#'
#' p <- UniDecParam(mzRange = c(1000, 2100), backgroundWidth = 100,
#'     chargeRange = c(5, 30), massRange = c(10000, 30000))
#' pp <- preprocessUniDec(sp, p)
#' range(Spectra::mz(pp)[[1L]])
#' max(Spectra::intensity(pp)[[1L]])
#'
#' res <- deconvoluteUniDec(pp, p, preprocess = FALSE)
#' massPeaks(res)$mass
#'
#' @name preprocessUniDec
NULL

#' @rdname preprocessUniDec
#'
#' @importMethodsFrom Spectra addProcessing
#'
#' @exportMethod preprocessUniDec
setMethod("preprocessUniDec", c("Spectra", "UniDecParam"), function(object,
    param, ...) {
    chkDots(...)
    addProcessing(object, .preprocessPeaks, config = .paramToConfig(param),
        smoothMethod = param@smoothMethod,
        backgroundMethod = param@backgroundMethod)
})

## Processing step for Spectra: x is a peaks matrix (mz, intensity).
.preprocessPeaks <- function(x, config, smoothMethod = "unidec",
    backgroundMethod = "unidec", ...) {
    if (!nrow(x))
        return(x)
    x <- as.matrix(x[, c("mz", "intensity"), drop = FALSE])
    .preprocessUniDec(x, config, smoothMethod = smoothMethod,
        backgroundMethod = backgroundMethod)
}

## TRUE if UniDec preprocessing is in the processing queue of `object`.
.hasUniDecPreprocessing <- function(object) {
    q <- slot(object, "processingQueue")
    any(vapply(q, function(s) identical(s@FUN, .preprocessPeaks),
        logical(1)))
}
