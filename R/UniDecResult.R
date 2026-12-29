## The result of deconvoluteUniDec(): the input spectra, the parameters and one
## UniDec result per spectrum.

## Source of the vendored UniDec code (src/unidec/UPSTREAM). Update it
## whenever src/unidec is copied again.
.UNIDEC_SOURCE <- "UniDec development commit b70e46a"

## Elements of the result of one spectrum (`result` of
## .deconvoluteOne()).
.RESULT_ELEMENTS <- c("processed", "mass", "fit", "baseline", "peaks",
    "rsquared", "uniscore", "error", "iterations", "charges", "mzgrid",
    "massgrid")

#' UniDec results
#'
#' @description
#' A `UniDecResult` holds the result of [deconvoluteUniDec()]: the input
#' spectra (a [Spectra::Spectra] object), the [UniDecParam] used, and
#' UniDec's result for each spectrum. The result of one spectrum is its
#' preprocessed spectrum, the deconvolved mass distribution, the fitted
#' spectrum, the charge state grids, the picked peaks with their scores,
#' and the fit statistics (R-squared, UniScore).
#'
#' The input spectra stay as they are: masses are never written into
#' their m/z values. The accessors below hand out the results as new
#' `Spectra` objects and tables. Each new `Spectra` has one spectrum per
#' input spectrum, in the same order, with the input's spectra variables
#' (such as `rtime` or `dataOrigin`) and an in-memory backend.
#'
#' `UniDecResult()` returns an empty object.
#'
#' @section Accessors:
#'
#' - `length(object)`: the number of spectra.
#' - `spectra(object)`: the input spectra.
#' - `processedSpectra(object)`: the preprocessed spectra (m/z and
#'   intensity as handed to the deconvolution, normalised if
#'   `normalizeData = TRUE`).
#' - `fitted(object)`: the spectra fitted by UniDec, at the m/z values of
#'   the preprocessed spectra and on their intensity scale.
#' - `massSpectra(object, type = "profile")`: the deconvolved mass
#'   distributions. **The `mz` values of these spectra are neutral masses
#'   in Da**, not m/z; use them only with functions that do not assume
#'   m/z (plotting, `combineSpectra()`, export, ...). Spectra variables
#'   `uniScore` and `rSquared` hold the fit statistics.
#'   `type = "peaks"` returns the picked peaks instead, as centroided
#'   spectra (mass, height), with the numeric values and scores of
#'   `massPeaks()` (`area` to `sdMass`, `dScore` to `fScore`) as peaks
#'   variables.
#' - `massPeaks(object, spectraVariables = character())`: a
#'   `DataFrame` with one row per peak of all spectra: `spectrumIndex`
#'   (position of the spectrum in `object`), the spectra variables of
#'   the input named in `spectraVariables` (for example a sample name
#'   stored as a spectra variable),
#'   `mass`, `height`, the values described in section *Peak values*
#'   (`area`, `centroid`, `avgCharge`, `sdCharge`, `sdMass`), the full
#'   width at half maximum (`fwhm`) and its
#'   bounds (`fwhmLow`, `fwhmHigh`), `badFwhm` (`TRUE` if the width could
#'   not be measured on both sides), the DScore (`dScore`) and its
#'   components: uniqueness and fit (`uScore`), mass peak shape
#'   (`mScore`), charge state distribution (`csScore`) and FWHM
#'   (`fScore`). After [matchSpecies()], further columns name the
#'   species of each peak (`species`, `matchMass`, `matchError`,
#'   `matchPpm`, `nMatches`, `counts`).
#' - `uniScore(object)`, `rSquared(object)`: `numeric`, one value per
#'   spectrum: UniDec's UniScore and the R-squared of the fit.
#' - `failures(object)`: `character`, one value per spectrum: the error
#'   message if the spectrum could not be deconvolved, `NA` if it could.
#'   See section *Failed spectra*.
#' - `param(object)`: the [UniDecParam] used.
#' - `object[i]`: the results of spectra `i` only.
#'
#' @section Failed spectra:
#'
#' A spectrum that [deconvoluteUniDec()] could not deconvolve keeps its
#' place in the result, so results and input spectra always match by
#' position. It has no peaks and `NA` as UniScore and R-squared, its
#' spectra from the accessors are empty, [quantify()] gives `NA` for it,
#' and plots of it are an error. `object[is.na(failures(object))]` keeps
#' the other spectra only.
#'
#' @section Peak values:
#'
#' Besides mass and height, `massPeaks()` gives for each peak, computed
#' as in UniDec's peak export:
#'
#' - `area`: the area of the mass distribution around the peak. The
#'   setting `integrationRange` of [UniDecParam] sets the masses it
#'   covers; by default they reach `peakWindow` to either side, which
#'   includes neighbouring peaks that are closer than that. Like the
#'   heights, areas are relative: with the default `peakNorm`, the
#'   largest area of a spectrum is 100. Areas compare peaks of different
#'   width better than heights do.
#' - `centroid`: the centre of gravity (Da) of the peak within its full
#'   width at half maximum. Unlike `mass`, the highest point, it is not
#'   tied to the mass bins.
#' - `avgCharge`, `sdCharge`: the average charge state of the peak and
#'   its standard deviation, weighted by the deconvolved intensity at
#'   each charge state. Charges are positive numbers in negative mode
#'   too.
#' - `sdMass`: how far the charge states disagree about the mass (Da):
#'   the intensity-weighted standard deviation of the mass at which each
#'   charge state has its maximum. A large value points to a wrong peak
#'   width, wrong charges or overlapping species. It is made of whole
#'   mass bins, so it is 0 if all charge states agree on the bin, and
#'   values below `massBinSize` are not resolved. For weak peaks it is
#'   only a rough guide: rounding differences between computers can move
#'   it by a few mass bins. It does not include
#'   errors that all charge states share, such as the m/z calibration,
#'   and is not the width of the peak.
#'
#' A value that has no signal to be computed from is `NA`.
#'
#' @section Picking peaks again:
#'
#' `pickPeaks(object, param)` picks and scores the peaks of every
#' spectrum again with the peak settings of `param` (`peakMethod`,
#' `peakWindow`, `peakThreshold`, `normThresh`, `peakNorm`,
#' `integrationRange` and the `"localMaxima"` settings), from the stored
#' mass distributions and grids, without running the deconvolution
#' again. All other settings of
#' `param` must equal those of `param(object)`; to change them, run
#' [deconvoluteUniDec()] again. The result stores `param`. This needs the
#' charge state grids, so it fails on results made with
#' `keepGrids = FALSE`. Matches from [matchSpecies()] are dropped; match
#' the new peaks again.
#'
#' @param x,object a `UniDecResult`.
#'
#' @param i `integer` or `logical`, the spectra to keep.
#'
#' @param param for `pickPeaks()`: a [UniDecParam] whose peak settings
#'     are used; defaults to `param(object)`.
#'
#' @param type for `massSpectra()`: `"profile"` (default) for the mass
#'     distributions, `"peaks"` for the picked peaks.
#'
#' @param spectraVariables for `massPeaks()`: `character`, spectra
#'     variables of the input to add to the table, one value per peak.
#'
#' @param j,drop ignored.
#'
#' @param ... not used; `pickPeaks()` warns about a further argument.
#'
#' @return See section *Accessors*. `UniDecResult()` returns an empty
#'     `UniDecResult`.
#'
#' @seealso [deconvoluteUniDec()], [UniDecParam()], [matchSpecies()]
#'
#' @examples
#' UniDecResult()
#'
#' ## A simulated spectrum of a 20 kDa protein with charges 10 to 20.
#' mz <- seq(900, 2200, by = 0.5)
#' centres <- (20000 + 10:20 * 1.007276467) / 10:20
#' intensity <- rowSums(sapply(centres, function(m)
#'     exp(-(mz - m)^2 / (2 * 1.5^2))))
#' res <- deconvoluteUniDec(cbind(mz = mz, intensity = intensity),
#'     UniDecParam(chargeRange = c(5, 30), massRange = c(10000, 30000)))
#'
#' failures(res)
#' massPeaks(res)
#' uniScore(res)
#' rSquared(res)
#' massSpectra(res)
#' ## Pick peaks again with a lower threshold, without deconvolving again.
#' p2 <- UniDecParam(chargeRange = c(5, 30), massRange = c(10000, 30000),
#'     peakThreshold = 0.01)
#' massPeaks(pickPeaks(res, p2))$mass
#'
#' pk <- massSpectra(res, type = "peaks")
#' Spectra::peaksData(pk, columns = Spectra::peaksVariables(pk))[[1L]]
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
#'     charge states and grids (`charges`, `mzgrid`, `massgrid`). After
#'     [matchSpecies()] also a `DataFrame` with one row per peak
#'     (`matches`). A failed spectrum has empty elements, and its error
#'     message in `failure`.
#'
#' @slot provenance `list` with the versions of unidecr, the vendored
#'     UniDec code, the date of the run, and the number of worker
#'     processes and threads per worker used.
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
        unidec = .UNIDEC_SOURCE, date = Sys.time())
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
    idx <- seq_along(x)[i]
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
        us <- uniScore(object)[!.failed(object)]
        cat(" Peaks: ", sum(npk), if (n > 1L) paste0(" (", min(npk),
            " to ", max(npk), " per spectrum)"), "\n", sep = "")
        if (length(us))
            cat(" UniScore: ", .formatRange(us), "\n", sep = "")
        if (length(us) < n)
            cat(" Failed: ", n - length(us), " (see failures())\n",
                sep = "")
    }
    pv <- object@provenance
    if (length(pv))
        cat(" unidecr ", pv$unidecr, ", ", pv$unidec, "\n", sep = "")
    invisible(NULL)
})

## ---- Accessors ----------------------------------------------------------

#' @rdname UniDecResult
#'
#' @exportMethod param
setMethod("param", "UniDecResult", function(object, ...) object@param)

#' @rdname UniDecResult
#'
#' @exportMethod uniScore
setMethod("uniScore", "UniDecResult", function(object, ...)
    vapply(object@results, function(r) r$uniscore, numeric(1)))

#' @rdname UniDecResult
#'
#' @exportMethod rSquared
setMethod("rSquared", "UniDecResult", function(object, ...)
    vapply(object@results, function(r) r$rsquared, numeric(1)))

#' @rdname UniDecResult
#'
#' @exportMethod failures
setMethod("failures", "UniDecResult", function(object, ...)
    vapply(object@results, function(r)
        if (.isFailed(r)) r$failure else NA_character_, character(1)))

## TRUE if `r`, the stored result of one spectrum, is a failure.
.isFailed <- function(r) !is.null(r$failure)

## .isFailed() for each spectrum of a UniDecResult.
.failed <- function(object)
    vapply(object@results, .isFailed, logical(1))

#' @rdname UniDecResult
#'
#' @exportMethod processedSpectra
setMethod("processedSpectra", "UniDecResult", function(object, ...) {
    .resultSpectra(object@spectra,
        lapply(object@results, function(r) r$processed))
})

#' @rdname UniDecResult
#'
#' @importFrom stats fitted
#'
#' @exportMethod fitted
setMethod("fitted", "UniDecResult", function(object, ...) {
    .resultSpectra(object@spectra, lapply(object@results, function(r)
        cbind(mz = r$processed[, "mz"], intensity = r$fit)))
})

#' @rdname UniDecResult
#'
#' @exportMethod massSpectra
setMethod("massSpectra", "UniDecResult", function(object,
    type = c("profile", "peaks"), ...) {
    type <- match.arg(type)
    stats <- list(uniScore = uniScore(object), rSquared = rSquared(object))
    if (type == "profile") {
        pk <- lapply(object@results, function(r)
            cbind(mz = r$mass[, "mass"], intensity = r$mass[, "intensity"]))
        return(.resultSpectra(object@spectra, pk, extra = stats))
    }
    pk <- lapply(object@results, function(r) {
        p <- .peakTable(r$peaks)
        p <- p[order(p$mass), , drop = FALSE]
        data.frame(mz = p$mass, intensity = p$height,
            p[, .PEAK_SCORE_VARIABLES, drop = FALSE])
    })
    .resultSpectra(object@spectra, pk, centroided = TRUE, extra = stats,
        peaksVariables = c("mz", "intensity", .PEAK_SCORE_VARIABLES))
})

#' @rdname UniDecResult
#'
#' @importFrom S4Vectors DataFrame
#'
#' @exportMethod massPeaks
setMethod("massPeaks", "UniDecResult", function(object,
    spectraVariables = character(), ...) {
    if (!is.character(spectraVariables) || anyNA(spectraVariables))
        stop("'spectraVariables' must be a character vector")
    miss <- setdiff(spectraVariables, Spectra::spectraVariables(
        object@spectra))
    if (length(miss))
        stop("not spectra variables of the input: ",
            paste(miss, collapse = ", "))
    pk <- lapply(seq_along(object@results), function(i) {
        p <- .peakTable(object@results[[i]]$peaks)
        cbind(spectrumIndex = rep(i, nrow(p)), p)
    })
    if (!length(pk))
        pk <- list(cbind(spectrumIndex = integer(), .peakTable(NULL)))
    out <- DataFrame(do.call(rbind, pk), check.names = FALSE)
    m <- lapply(object@results, function(r) r$matches)
    if (length(m) && !is.null(m[[1L]]))
        out <- cbind(out, do.call(rbind, m))
    if (length(spectraVariables)) {
        sv <- spectraData(object@spectra, columns = spectraVariables)
        out <- cbind(out[, "spectrumIndex", drop = FALSE],
            sv[out$spectrumIndex, , drop = FALSE],
            out[, -1L, drop = FALSE])
    }
    out
})

#' @rdname UniDecResult
#'
#' @importMethodsFrom Spectra pickPeaks
#'
#' @exportMethod pickPeaks
setMethod("pickPeaks", "UniDecResult", function(object,
    param = object@param, ...) {
    chkDots(...)
    if (!is(param, "UniDecParam"))
        stop("'param' must be a UniDecParam object")
    .checkPeakSettingsOnly(object@param, param)
    config <- .paramToConfig(param)
    object@results <- lapply(seq_along(object@results), function(i)
        .repickOne(object@results[[i]], i, config, param))
    object@param <- param
    object
})

## Stop if `new` differs from `old` in anything but the peak settings.
.checkPeakSettingsOnly <- function(old, new, fun = "pickPeaks()") {
    m <- .UNIDEC_PARAM_MAP
    fixed <- m$slot[m$group != "peaks"]
    same <- vapply(fixed, function(s) identical(slot(old, s), slot(new, s)),
        logical(1))
    if (!all(same))
        stop(fun, " can change only the peak settings; these ",
            "differ: ", paste(fixed[!same], collapse = ", "),
            ". Run deconvoluteUniDec() again instead.")
    invisible(TRUE)
}

## Pick and score the peaks of one stored result again.
.repickOne <- function(r, i, config, param) {
    r$matches <- NULL
    if (.isFailed(r))
        return(r)
    if (!length(r$mzgrid) || !length(r$massgrid))
        stop("spectrum ", i, ": the charge state grids were not kept ",
            "(keepGrids = FALSE); run deconvoluteUniDec() again",
            call. = FALSE)
    core <- list(mass = data.frame(mass = r$mass[, "mass"],
            intensity = r$mass[, "intensity"]),
        fit = r$fit, charges = r$charges, mzgrid = .unpackGrid(r$mzgrid),
        massgrid = .unpackGrid(r$massgrid), rsquared = r$rsquared)
    pk <- .unidecPeaks(core, r$processed[, "mz"], config,
        method = param@peakMethod, halfWindowSize = param@halfWindowSize,
        noise = param@noise, snr = param@snr, k = param@k)
    r$peaks <- pk$peaks
    r$uniscore <- pk$uniscore
    r
}

## Peak table columns: public name = internal name of .scorePeaks().
.PEAK_COLUMNS <- c(mass = "mass", height = "height", area = "area",
    centroid = "centroid", avgCharge = "avgCharge",
    sdCharge = "sdCharge", sdMass = "sdMass", fwhm = "errorFWHM",
    fwhmLow = "fwhmLow", fwhmHigh = "fwhmHigh", badFwhm = "badFWHM",
    dScore = "dscore", uScore = "uscore", mScore = "mscore",
    csScore = "cs_score", fScore = "fscore")

## Numeric peak variables of massSpectra(type = "peaks").
.PEAK_SCORE_VARIABLES <- c("area", "centroid", "avgCharge", "sdCharge",
    "sdMass", "fwhm", "dScore", "uScore", "mScore", "csScore", "fScore")

## The peaks of one spectrum with the public column names. Columns that
## the peak picking did not produce (no peaks found) are NA.
.peakTable <- function(p) {
    n <- if (is.null(p)) 0L else nrow(p)
    out <- lapply(names(.PEAK_COLUMNS), function(nm) {
        v <- if (!is.null(p)) p[[.PEAK_COLUMNS[[nm]]]]
        if (is.null(v))
            v <- if (nm == "badFwhm") rep(NA, n) else rep(NA_real_, n)
        if (nm == "badFwhm") as.logical(v) else as.numeric(v)
    })
    names(out) <- names(.PEAK_COLUMNS)
    as.data.frame(out, optional = TRUE)
}

## A Spectra with the spectra variables of `sp` (in-memory backend) and
## the peaks in `peaks` (a list of matrices or data frames, one per
## spectrum, with columns mz and intensity and any `peaksVariables`).
## `extra` is a named list of further spectra variables.
#' @importMethodsFrom ProtGenerics spectraVariables spectraData
#' @noRd
.resultSpectra <- function(sp, peaks, centroided = FALSE, extra = list(),
    peaksVariables = c("mz", "intensity")) {
    drop <- c(ProtGenerics::peaksVariables(sp), "mz", "intensity",
        "dataStorage", "centroided", names(extra))
    sd <- spectraData(sp, columns = setdiff(spectraVariables(sp), drop))
    sd$centroided <- rep(centroided, nrow(sd))
    for (nm in names(extra))
        sd[[nm]] <- extra[[nm]]
    for (v in peaksVariables)
        sd[[v]] <- lapply(peaks, function(p) unname(as.numeric(p[, v])))
    Spectra::Spectra(sd, peaksVariables = peaksVariables)
}

## Stop unless `x` is TRUE or FALSE.
.checkFlag <- function(x, name) {
    if (!is.logical(x) || length(x) != 1L || is.na(x))
        stop("'", name, "' must be TRUE or FALSE")
    invisible(TRUE)
}

## "a" for one distinct value, "a to b" otherwise, 3 significant digits.
.formatRange <- function(x) {
    r <- signif(range(x), 3L)
    if (r[1L] == r[2L]) format(r[1L]) else paste(format(r), collapse = " to ")
}

#' Deconvolve spectra with UniDec
#'
#' @description
#' `deconvoluteUniDec()` runs UniDec's 1D workflow on each spectrum:
#' preprocessing, deconvolution of the charge states into a mass
#' distribution, peak picking and scoring. All settings come from a
#' [UniDecParam] object. The result is a [UniDecResult].
#'
#' Each spectrum is deconvolved on its own. To deconvolve the sum of
#' several scans, combine them first with [combineScans()]. Any
#' processing steps queued on the `Spectra` (for example with
#' `Spectra::addProcessing()`) are applied before UniDec's own
#' preprocessing.
#'
#' If the spectra variable `polarity` is set (0 negative, 1 positive),
#' `deconvoluteUniDec()` checks it against the sign of the parameter
#' `adductMass` and warns if they disagree, because every mass would then
#' be off by about 2 Da per charge. It does not change the sign. UniDec
#' itself sets the sign from the polarity in the file. A matrix or data
#' frame has no polarity, so nothing is checked.
#'
#' UniDec expects profile spectra. `deconvoluteUniDec()` warns if the
#' spectra variable `centroided` marks spectra as centroided. If it is
#' `NA`, as for a matrix or data frame, nothing is checked.
#'
#' A spectrum that cannot be deconvolved, for example because it is empty
#' or has missing values, does not stop the others. It keeps its place in
#' the result, marked as failed, and a warning reports it; `failures()`
#' gives the error messages (see [UniDecResult]). If every spectrum
#' fails, as with settings that do not suit the data,
#' `deconvoluteUniDec()` stops with the first error.
#'
#' The memory for the deconvolution grows with the square of the density
#' of the data points. A spectrum that would need more than 4.3 GB for the
#' peak shapes fails; merge data points with `mzBinSize` (see
#' [UniDecParam]) in that case.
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
#' @param preprocess `logical(1)`, run UniDec's preprocessing (default
#'     `TRUE`). Set it to `FALSE` for spectra that were already
#'     preprocessed, for example with [preprocessUniDec()]; their m/z
#'     values must then be strictly increasing.
#'
#' @param keepGrids `logical(1)`, keep the charge state grids (intensity
#'     per data point or mass and charge state) in the result. They are
#'     needed by [plotChargeStates()], [plotUniDec()] and `pickPeaks()`
#'     on the result. They are stored compressed and without loss,
#'     typically 0.05 to 5 MB per spectrum (UniDec's example spectra;
#'     the size grows with the number of data points, masses and charge
#'     states). `FALSE` drops them after the peaks are scored, which
#'     saves memory with hundreds of spectra. Default `TRUE`.
#'
#' @param cores `integer(1)`, the number of CPU cores to use. Default
#'     `1L` (no parallel processing). With more than one core, unidecr
#'     splits them between worker processes, which deconvolve whole
#'     spectra, and threads, which share the work on one spectrum; see
#'     "Parallel processing" below.
#'
#' @param BPPARAM `NULL` (default) or a
#'     [BiocParallel::BiocParallelParam]. With `NULL`, unidecr chooses
#'     the workers from `cores`. Give a `BPPARAM` to choose the workers
#'     yourself, for example on a cluster; each worker then gets
#'     `cores` divided by the number of workers as threads (at least
#'     one; always one without OpenMP).
#'
#' @return A [UniDecResult].
#'
#' @section Parallel processing:
#' unidecr can spread the work over several CPU cores in two ways.
#' Worker processes ([BiocParallel]) each deconvolve whole spectra;
#' they scale well, but each is a separate R process that needs its own
#' memory (about 0.5 GB) and start-up time (3 to 7 s in all on Windows,
#' where each worker is a new R session that loads unidecr). Threads
#' (OpenMP) share the deconvolution core of one spectrum; they add no
#' memory, but preprocessing, peak picking and scoring stay on one
#' thread. The results are the same in every case.
#'
#' `cores` sets how many cores to use in total, and unidecr splits them
#' by the number of spectra `N`, following timings on UniDec's example
#' spectra (1 to 8 cores, 1 to 122 spectra). With `cores = 1`, one
#' spectrum runs after another on one thread. With more cores, on
#' Windows:
#' - `N < 8 * cores`: no workers, `cores` threads;
#' - `N >= 8 * cores`: `cores` workers with one thread each.
#'
#' On Linux and macOS, where workers start almost at once:
#' - one spectrum, or `N < cores / 2`: no workers, `cores` threads;
#' - `cores / 2 <= N < cores`: `cores / 2` workers with two threads
#'   each;
#' - `N >= cores`: `cores` workers with one thread each.
#'
#' Threads need a build of unidecr with OpenMP, which Apple's default
#' compiler on macOS does not support. Without it, every split has one
#' thread per worker, and unidecr starts one worker per spectrum, up to
#' `cores`; a single spectrum then runs on one core.
#'
#' Workers are [BiocParallel::SnowParam()] on Windows and
#' [BiocParallel::MulticoreParam()] elsewhere. The split used is stored
#' in the result (slot `provenance`). Keep `cores` at or below the number
#' of physical cores; [parallel::detectCores()] counts logical ones. For
#' hundreds of spectra, `keepGrids = FALSE` also reduces the data the
#' workers send back.
#'
#' @references Marty MT, Baldwin AJ, Marklund EG, Hochberg GKA, Benesch
#'     JLP, Robinson CV (2015). Bayesian deconvolution of mass and ion
#'     mobility spectra: from binary interactions to polydisperse
#'     ensembles. *Analytical Chemistry* 87(8), 4370-4376.
#'     \doi{10.1021/acs.analchem.5b00140}
#'
#' @seealso [UniDecParam()], [readUniDecConfig()], [UniDecResult]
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
#' res <- deconvoluteUniDec(x, p)
#' res
#'
#' @importFrom BiocParallel bpmapply
#'
#' @importMethodsFrom ProtGenerics peaksData
#'
#' @export
deconvoluteUniDec <- function(object, param, preprocess = TRUE,
    keepGrids = TRUE, cores = 1L, BPPARAM = NULL) {
    if (!inherits(object, c("Spectra", "matrix", "data.frame")))
        stop("'object' must be a Spectra object, a matrix or a data frame")
    if (!inherits(param, "UniDecParam"))
        stop("'param' must be a UniDecParam object")
    if (!inherits(object, "Spectra"))
        object <- .asOneSpectrum(object)
    .checkFlag(preprocess, "preprocess")
    .checkFlag(keepGrids, "keepGrids")
    cores <- .checkCount(cores, "cores")
    if (preprocess && .hasUniDecPreprocessing(object))
        warning("the spectra already have UniDec preprocessing queued ",
            "(preprocessUniDec()); use 'preprocess = FALSE' to run it ",
            "only once")
    pks <- .readPeaks(object)
    .checkCentroided(object$centroided)
    .checkPolarity(object$polarity, param@adductMass)
    sp <- .splitCores(length(pks), cores, BPPARAM)
    ## Forked workers must not inherit OpenMP threads of this process.
    if (sp$workers > 1L)
        .ompReleaseThreads()
    res <- tryCatch(bpmapply(.deconvoluteOne, pks, seq_along(pks),
        MoreArgs = list(param = param, preprocess = preprocess,
            keepGrids = keepGrids, threads = sp$threads),
        SIMPLIFY = FALSE, USE.NAMES = FALSE, BPPARAM = sp$BPPARAM),
        bplist_error = .stopFirstError)
    for (r in res)
        for (w in r$warnings)
            warning(w, call. = FALSE)
    res <- lapply(res, function(r) r$result)
    .reportFailures(res)
    pv <- .provenance()
    pv[c("workers", "threads")] <- list(sp$workers, sp$threads)
    new("UniDecResult", spectra = object, param = param, results = res,
        provenance = pv)
}

## The peaks matrix of each spectrum. If reading them fails, for example
## in a queued processing step, they are read one by one, and a spectrum
## that fails is replaced by its error message.
.readPeaks <- function(object) {
    read <- function(x) as.list(peaksData(x,
        columns = c("mz", "intensity")))
    tryCatch(read(object), error = function(e)
        lapply(seq_along(object), function(i)
            tryCatch(read(object[i])[[1L]], error = conditionMessage)))
}

## Warn about failed spectra; stop if all of them failed. `res` is the
## list of stored results.
.reportFailures <- function(res) {
    failed <- which(vapply(res, .isFailed, logical(1)))
    if (!length(failed))
        return(invisible(TRUE))
    first <- paste0("spectrum ", failed[1L], ": ",
        res[[failed[1L]]]$failure)
    if (length(failed) == length(res))
        stop(first, call. = FALSE)
    warning(length(failed), " of ", length(res), " spectra could not be ",
        "deconvolved and have no result; see failures(). First: ", first,
        call. = FALSE)
    invisible(FALSE)
}

## Warn if spectra are marked as centroided (NA is unknown).
.checkCentroided <- function(centroided) {
    cent <- which(centroided)
    if (!length(cent))
        return(invisible(TRUE))
    warning(length(cent), " of ", length(centroided), " spectra are ",
        "marked as centroided (first: ", cent[1L], "), but UniDec needs ",
        "profile spectra; use the profile data, or set the spectra ",
        "variable 'centroided' to FALSE if the mark is wrong",
        call. = FALSE)
    invisible(FALSE)
}

## Stop if a spectrum has no data points.
.checkNotEmpty <- function(pks) {
    empty <- which(vapply(pks, nrow, integer(1)) == 0L)
    if (length(empty))
        stop(length(empty), " of ", length(pks), " spectra have no data ",
            "points (first: ", empty[1L], "); remove them first, for ",
            "example with Spectra::filterEmptySpectra()", call. = FALSE)
    invisible(TRUE)
}

## Warn if the polarity of a spectrum (0 negative, 1 positive; anything
## else is unknown) and the sign of the adduct mass disagree.
.checkPolarity <- function(polarity, adductMass) {
    wrong <- which(polarity == if (adductMass > 0) 0L else 1L)
    if (adductMass == 0 || !length(wrong))
        return(invisible(TRUE))
    mode <- if (adductMass > 0) "negative" else "positive"
    warning(length(wrong), " of ", length(polarity), " spectra are in ",
        mode, " mode (first: ", wrong[1L], "), but 'adductMass' is ",
        .formatSlot(adductMass), ", so their masses are off by about ",
        .formatSlot(signif(2 * abs(adductMass), 3L)), " Da per charge; ",
        "use adductMass = ", .formatSlot(-adductMass), " for ", mode,
        " mode", call. = FALSE)
    invisible(FALSE)
}

## Raise the first error of a spectrum itself instead of BiocParallel's
## summary of all of them.
.stopFirstError <- function(e) {
    res <- attr(e, "result")
    failed <- vapply(res, inherits, logical(1), what = "remote_error")
    stop(if (any(failed)) conditionMessage(res[[which(failed)[1L]]])
        else conditionMessage(e), call. = FALSE)
}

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

## Stop unless `x` is one positive whole number; return it as integer.
.checkCount <- function(x, name) {
    if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 1 ||
        x != round(x) || x > .Machine$integer.max)
        stop("'", name, "' must be a positive whole number", call. = FALSE)
    as.integer(x)
}

## Workers and threads per worker for `n` spectra on `cores` cores (the
## rule in ?deconvoluteUniDec). Without OpenMP (`openmp = FALSE`) threads do
## nothing, so only workers can use the cores. On Windows, workers are new
## R sessions; starting them takes seconds, which only large sets make up.
.splitWorkers <- function(n, cores, openmp = .ompAvailable(),
    windows = .Platform$OS.type == "windows") {
    if (!openmp)
        return(c(workers = max(1L, min(n, cores)), threads = 1L))
    if (cores == 1L || n <= 1L || n < cores * (if (windows) 8 else 0.5))
        return(c(workers = 1L, threads = cores))
    if (n < cores) {
        w <- cores %/% 2L
        return(c(workers = w, threads = cores %/% w))
    }
    c(workers = cores, threads = 1L)
}

## The backend, workers and threads per worker: from .splitWorkers(), or
## for a BPPARAM given by the user its workers and a share of the cores.
#' @importFrom BiocParallel SerialParam SnowParam MulticoreParam
#'     bpnworkers
#' @noRd
.splitCores <- function(n, cores, BPPARAM = NULL,
    openmp = .ompAvailable()) {
    if (!is.null(BPPARAM)) {
        if (!is(BPPARAM, "BiocParallelParam"))
            stop("'BPPARAM' must be NULL or a BiocParallelParam")
        w <- if (is(BPPARAM, "SerialParam")) 1L else bpnworkers(BPPARAM)
        return(list(BPPARAM = BPPARAM, workers = as.integer(w),
            threads = if (openmp) max(1L, cores %/% as.integer(w))
                else 1L))
    }
    s <- .splitWorkers(n, cores, openmp)
    w <- unname(s["workers"])
    bp <- if (w == 1L) SerialParam()
        else if (.Platform$OS.type == "windows") SnowParam(w)
        else MulticoreParam(w)
    list(BPPARAM = bp, workers = w, threads = unname(s["threads"]))
}

## UniDec's workflow for the peaks matrix of spectrum `i`, with
## `threads` OpenMP threads for the core, set in the process that runs
## this (the main process or a BiocParallel worker). Returns the result
## and the warnings, which BiocParallel would drop, as text. An error
## gives .failedResult(), so that the other spectra go on. `x` is the
## error message instead if the spectrum could not be read.
.deconvoluteOne <- function(x, i, param, preprocess = TRUE,
    keepGrids = TRUE, threads = 1L) {
    log <- new.env()
    log$warnings <- character()
    res <- tryCatch(withCallingHandlers({
        if (is.character(x))
            stop(x)
        if (!nrow(x))
            stop("no data points")
        .runUniDec(x, .paramToConfig(param),
            preprocess = preprocess, threads = threads,
            peakMethod = param@peakMethod,
            smoothMethod = param@smoothMethod,
            backgroundMethod = param@backgroundMethod,
            halfWindowSize = param@halfWindowSize, noise = param@noise,
            snr = param@snr, k = param@k)
        }, warning = function(w) {
            log$warnings <- c(log$warnings, paste0("spectrum ", i, ": ",
                conditionMessage(w)))
            invokeRestart("muffleWarning")
        }), error = conditionMessage)
    if (is.character(res))
        return(list(result = .failedResult(res), warnings = log$warnings))
    core <- res$core
    out <- list(processed = res$processed,
        mass = as.matrix(res$mass[, c("mass", "intensity")]),
        fit = res$fit, baseline = core$baseline, peaks = res$peaks,
        rsquared = res$rsquared, uniscore = res$uniscore,
        error = core$error, iterations = core$iterations,
        charges = core$charges, mzgrid = .packGrid(core$mzgrid),
        massgrid = .packGrid(core$massgrid))
    if (!keepGrids)
        out$mzgrid <- out$massgrid <- matrix(numeric(), 0L, 0L)
    list(result = out, warnings = log$warnings)
}

## The stored result of a spectrum that failed with the error `message`:
## the elements of .RESULT_ELEMENTS without data, and the message.
.failedResult <- function(message) {
    none <- matrix(numeric(), 0L, 2L)
    list(processed = `colnames<-`(none, c("mz", "intensity")),
        mass = `colnames<-`(none, c("mass", "intensity")),
        fit = numeric(), baseline = numeric(),
        peaks = data.frame(mass = numeric(), height = numeric()),
        rsquared = NA_real_, uniscore = NA_real_, error = NA_real_,
        iterations = NA_integer_, charges = integer(),
        mzgrid = matrix(numeric(), 0L, 0L),
        massgrid = matrix(numeric(), 0L, 0L), failure = message)
}
