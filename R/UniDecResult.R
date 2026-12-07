## The result of deconvolute(): the input spectra, the parameters and one
## UniDec result per spectrum (D-023).

## Source of the vendored UniDec code (src/unidec/UPSTREAM). Update it
## whenever src/unidec is copied again.
.UNIDEC_SOURCE <- "UniDec development commit 8696e6f"

## Elements of the result of one spectrum, as .deconvoluteOne() returns
## them.
.RESULT_ELEMENTS <- c("processed", "mass", "fit", "baseline", "peaks",
    "rsquared", "uniscore", "error", "iterations", "charges", "mzgrid",
    "massgrid")

#' UniDec results
#'
#' @description
#' A `UniDecResult` holds the result of [deconvolute()]: the input
#' spectra (a [Spectra::Spectra] object), the [UniDecParam] used, and
#' UniDec's result for each spectrum. The result of one spectrum is its
#' preprocessed spectrum, the deconvolved mass distribution, the fitted
#' spectrum, the charge state grids, the picked peaks with their scores,
#' and the fit statistics (R-squared, UniScore). The masses are kept
#' apart from the input spectra; they are never put into the m/z values
#' of a `Spectra`, where m/z-based functions would misread them.
#'
#' Accessors that return these parts as `Spectra` objects and tables
#' come with a later version. Available now:
#' - `length(x)`: the number of spectra.
#' - `spectra(x)`: the input spectra.
#' - `x[i]`: the results of spectra `i` only.
#'
#' `UniDecResult()` returns an empty object.
#'
#' @param x,object a `UniDecResult`.
#'
#' @param i `integer` or `logical`, the spectra to keep.
#'
#' @param j,drop,... ignored.
#'
#' @return `UniDecResult()` and `[` return a `UniDecResult`; `length()`
#'     an `integer(1)`; `spectra()` a `Spectra`.
#'
#' @seealso [deconvolute()], [UniDecParam()]
#'
#'
#' @examples
#' UniDecResult()
#'
#' @name UniDecResult
NULL

#' @rdname UniDecResult
#'
#' @slot spectra a `Spectra`, the input spectra.
#'
#' @slot param the [UniDecParam] used.
#'
#' @slot results `list`, one element per spectrum, each a `list` of the
#'     preprocessed spectrum (`processed`), the mass distribution
#'     (`mass`), the fit (`fit`, `baseline`), the peaks (`peaks`), the fit
#'     statistics (`rsquared`, `uniscore`, `error`, `iterations`), and the
#'     charge states and grids (`charges`, `mzgrid`, `massgrid`).
#'
#' @slot provenance `list` with the versions of unidecr, the vendored
#'     UniDec code and FFTW, and the date of the run.
#'
#' @importClassesFrom Spectra Spectra
#'
#' @exportClass UniDecResult
setClass("UniDecResult",
    slots = c(spectra = "Spectra", param = "UniDecParam",
        results = "list", provenance = "list"),
    prototype = prototype(spectra = Spectra::Spectra(),
        param = new("UniDecParam"), results = list(),
        provenance = list()))

.validUniDecResult <- function(object) {
    if (length(object@results) != length(object@spectra))
        return("'results' must have one element per spectrum")
    ok <- vapply(object@results, function(r)
        is.list(r) && all(.RESULT_ELEMENTS %in% names(r)), logical(1))
    if (!all(ok))
        return(paste0("each element of 'results' must be a list with ",
            "elements ", paste(.RESULT_ELEMENTS, collapse = ", ")))
    TRUE
}

setValidity("UniDecResult", .validUniDecResult)

#' @rdname UniDecResult
#'
#' @export
UniDecResult <- function() {
    new("UniDecResult")
}

## Versions and date of a run.
.provenance <- function() {
    list(unidecr = as.character(utils::packageVersion("unidecr")),
        unidec = .UNIDEC_SOURCE, fftw = fftwVersion(), date = Sys.time())
}

#' @rdname UniDecResult
#'
#' @exportMethod length
setMethod("length", "UniDecResult", function(x) length(x@results))

#' @rdname UniDecResult
#'
#' @importMethodsFrom ProtGenerics spectra
#'
#' @exportMethod spectra
setMethod("spectra", "UniDecResult", function(object, ...) object@spectra)

#' @rdname UniDecResult
#'
#' @exportMethod [
setMethod("[", "UniDecResult", function(x, i, j, ..., drop = FALSE) {
    if (missing(i))
        return(x)
    idx <- seq_len(length(x))[i]
    if (anyNA(idx))
        stop("index out of bounds")
    x@spectra <- x@spectra[idx]
    x@results <- x@results[idx]
    x
})

#' @rdname UniDecResult
#'
#' @exportMethod show
setMethod("show", "UniDecResult", function(object) {
    n <- length(object)
    cat("UniDecResult with ", n, if (n == 1L) " spectrum" else " spectra",
        "\n", sep = "")
    p <- object@param
    cat(" Charges ", .formatSlot(p@chargeRange[1L]), " to ",
        .formatSlot(p@chargeRange[2L]), ", masses ",
        .formatSlot(p@massRange[1L]), " to ",
        .formatSlot(p@massRange[2L]), " Da\n", sep = "")
    if (n) {
        npk <- vapply(object@results, function(r) nrow(r$peaks),
            integer(1))
        us <- vapply(object@results, function(r) r$uniscore, numeric(1))
        cat(" Peaks: ", sum(npk), if (n > 1L) paste0(" (", min(npk),
            " to ", max(npk), " per spectrum)"), "\n", sep = "")
        cat(" UniScore: ", .formatRange(us), "\n", sep = "")
    }
    pv <- object@provenance
    if (length(pv))
        cat(" unidecr ", pv$unidecr, ", ", pv$unidec, ", ", pv$fftw, "\n",
            sep = "")
    invisible(NULL)
})

## "a" for one distinct value, "a to b" otherwise, 3 significant digits.
.formatRange <- function(x) {
    r <- signif(range(x), 3L)
    if (r[1L] == r[2L]) format(r[1L]) else paste(format(r), collapse = " to ")
}

#' Deconvolve spectra with UniDec
#'
#' @description
#' `deconvolute()` runs UniDec's 1D workflow on each spectrum:
#' preprocessing, deconvolution of the charge states into a mass
#' distribution, peak picking and scoring. All settings come from a
#' [UniDecParam] object. The result is a [UniDecResult].
#'
#' Each spectrum is deconvolved on its own. To deconvolve the sum of
#' several scans, combine them first, for example with
#' `Spectra::combineSpectra()`. Any processing steps queued on the
#' `Spectra` (for example with `Spectra::addProcessing()`) are applied
#' before UniDec's own preprocessing.
#'
#' A numeric matrix or data frame with columns `mz` and `intensity` (or
#' any two columns, in that order) is treated as one spectrum.
#'
#' @param object a [Spectra::Spectra] object, or a numeric `matrix` or
#'     `data.frame` with columns `mz` and `intensity`. UniDec expects
#'     profile (not centroided) data with m/z in increasing order.
#'
#' @param param a [UniDecParam] object with the settings.
#'
#' @param keepGrids `logical(1)`, keep the charge state grids (intensity
#'     per data point or mass and charge state) in the result. They are
#'     needed to re-score peaks; `FALSE` saves memory with many spectra.
#'     Default `TRUE`.
#'
#' @param BPPARAM a [BiocParallel::BiocParallelParam] to deconvolve
#'     spectra in parallel. Default [BiocParallel::SerialParam()].
#'
#' @param ... ignored.
#'
#' @return A [UniDecResult].
#'
#' @references Marty MT, Baldwin AJ, Marklund EG, Hochberg GKA, Benesch
#'     JLP, Robinson CV (2015). Bayesian deconvolution of mass and ion
#'     mobility spectra: from binary interactions to polydisperse
#'     ensembles. *Analytical Chemistry* 87(8), 4370-4376.
#'     \doi{10.1021/acs.analchem.5b00140}
#'
#' @seealso [UniDecParam()], [readUniDecConfig()], [UniDecResult]
#'
#'
#' @examples
#' ## A simulated spectrum of a 20 kDa protein with charges 10 to 20.
#' mz <- seq(900, 2200, by = 0.5)
#' centres <- (20000 + 10:20 * 1.007276467) / 10:20
#' intensity <- rowSums(sapply(centres, function(m)
#'     exp(-(mz - m)^2 / (2 * 1.5^2))))
#' x <- cbind(mz = mz, intensity = intensity)
#'
#' p <- UniDecParam(chargeRange = c(5, 30), massRange = c(10000, 30000))
#' res <- deconvolute(x, p)
#' res
#'
#' @name deconvolute
NULL

#' @rdname deconvolute
#'
#' @importFrom BiocParallel bpmapply SerialParam
#'
#' @importMethodsFrom ProtGenerics peaksData
setMethod("deconvolute", c("Spectra", "UniDecParam"), function(object,
    param, keepGrids = TRUE, BPPARAM = SerialParam(), ...) {
    if (!is.logical(keepGrids) || length(keepGrids) != 1L ||
        is.na(keepGrids))
        stop("'keepGrids' must be TRUE or FALSE")
    pks <- as.list(peaksData(object, columns = c("mz", "intensity")))
    res <- bpmapply(.deconvoluteOne, pks, seq_along(pks),
        MoreArgs = list(param = param, keepGrids = keepGrids),
        SIMPLIFY = FALSE, USE.NAMES = FALSE, BPPARAM = BPPARAM)
    new("UniDecResult", spectra = object, param = param, results = res,
        provenance = .provenance())
})

#' @rdname deconvolute
setMethod("deconvolute", c("matrix", "UniDecParam"), function(object,
    param, ...) {
    deconvolute(.asOneSpectrum(object), param, ...)
})

#' @rdname deconvolute
setMethod("deconvolute", c("data.frame", "UniDecParam"), function(object,
    param, ...) {
    deconvolute(.asOneSpectrum(object), param, ...)
})

## A peaks matrix or data frame as a Spectra with one MS1 spectrum.
.asOneSpectrum <- function(x) {
    if (all(c("mz", "intensity") %in% colnames(x)))
        x <- x[, c("mz", "intensity")]
    x <- .checkPeaksMatrix(x)
    sd <- S4Vectors::DataFrame(msLevel = 1L)
    sd$mz <- list(unname(x[, "mz"]))
    sd$intensity <- list(unname(x[, "intensity"]))
    Spectra::Spectra(sd)
}

## UniDec's workflow for the peaks matrix of spectrum `i`.
.deconvoluteOne <- function(x, i, param, keepGrids = TRUE) {
    res <- tryCatch(.runUniDec(x, .paramToConfig(param),
        peakMethod = param@peakMethod, smoothMethod = param@smoothMethod,
        backgroundMethod = param@backgroundMethod,
        halfWindowSize = param@halfWindowSize, noise = param@noise,
        snr = param@snr, k = param@k),
        error = function(e)
            stop("spectrum ", i, ": ", conditionMessage(e), call. = FALSE))
    core <- res$core
    out <- list(processed = res$processed,
        mass = as.matrix(res$mass[, c("mass", "intensity")]),
        fit = res$fit, baseline = core$baseline, peaks = res$peaks,
        rsquared = res$rsquared, uniscore = res$uniscore,
        error = core$error, iterations = core$iterations,
        charges = core$charges, mzgrid = core$mzgrid,
        massgrid = core$massgrid)
    if (!keepGrids)
        out$mzgrid <- out$massgrid <- matrix(numeric(), 0L, 0L)
    out
}
