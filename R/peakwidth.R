## Code copied from: UniDec v.9.0.2 (Python, ported to R; license in
## inst/COPYRIGHTS). Assisted-by: Claude
##
## Suggest a peak width and peak shape: a port of Python UniDec's
## auto_peak_width() and autocorr() (unidec/tools.py) and of the peak
## fit they use (isolated_peak_fit(), unidec/modules/fitting.py).
##
## UniDec fits the tallest peak only and reports the width whatever the
## quality of the fit. unidecr adds two checks: the R squared of that
## fit, which is repeated in a narrower window if it is poor, and the
## widths of the other tall peaks, read at half height.

#' Suggest a peak width and peak shape
#'
#' @description
#' `peakWidth` is the setting of [UniDecParam()] that most easily leads
#' to a wrong mass. `suggestPeakWidth()` estimates it from the data, as
#' UniDec's automatic peak width does, and checks whether the estimate
#' can be trusted. It only suggests: [deconvoluteUniDec()] never uses the
#' result unless you pass it on.
#'
#' @details
#' Each spectrum is preprocessed with the settings in `param`. Then:
#'
#' 1. The autocorrelation of the spectrum (how well it matches a shifted
#'    copy of itself) gives the distance between neighbouring peaks, and
#'    with it a window around the tallest peak.
#' 2. The three peak shapes of UniDec, each on a constant background,
#'    are fitted to the tallest peak by least squares. The shape with
#'    the smallest error is suggested, with its full width at half
#'    maximum. If none fits well (R squared below 0.9), which happens
#'    when the window reaches into the neighbouring peaks, the fit is
#'    repeated with half the window. UniDec has no such second try.
#' 3. As a check that UniDec does not make, the width of every peak of
#'    at least a quarter of the maximum is read at half its height.
#'
#' @section Status:
#'
#' - `"ok"`: the fit describes the tallest peak, and the tall peaks have
#'   similar widths.
#' - `"poorFit"`: the fit has an R squared below 0.9 or was not possible
#'   (fewer than six data points). The usual reasons are overlapping
#'   peaks and noise; smoothing (`smoothWidth`) can help.
#' - `"widthsDiffer"`: the widest tall peak is more than three times as
#'   wide as the narrowest, so the tallest peak does not speak for the
#'   others. UniDec uses one width for the whole spectrum; crop it with
#'   `mzRange` to the peaks of interest, or start from `medianWidth`.
#' - `"noPeak"`: no peak was found.
#'
#' Unless the status is `"ok"`, `peakWidth` and `peakShape` are `NA` and
#' a warning is given. `medianWidth` is then a starting value to try.
#'
#' A width that fits a single peak is not always the best one for the
#' deconvolution, and a higher [rSquared()] does not prove a better
#' width, because narrow peaks can fit almost any spectrum. Compare the
#' masses and their DScores over a few widths.
#'
#' @param object a [Spectra::Spectra] object with profile data, or one
#'     spectrum as a matrix or data frame with columns `mz` and
#'     `intensity`, as for [deconvoluteUniDec()].
#'
#' @param param a [UniDecParam]; only its preprocessing settings are
#'     used.
#'
#' @param preprocess `logical(1)`, run UniDec's preprocessing (default
#'     `TRUE`). Use `FALSE` for spectra that are already preprocessed.
#'
#' @param ... for the matrix and data frame methods: passed to the
#'     `Spectra` method, where a further argument gives a warning.
#'
#' @return A [S4Vectors::DataFrame] with one row per spectrum:
#'     - `spectrumIndex`: index of the spectrum in `object`;
#'     - `peakWidth`, `peakShape`: the suggestion, in the form that
#'       [UniDecParam()] takes, or `NA`;
#'     - `status`: see section *Status*;
#'     - `mz`: m/z of the tallest peak;
#'     - `rSquared`: R squared of the fit to that peak;
#'     - `medianWidth`, `minWidth`, `maxWidth`: widths of the tall peaks
#'       at half height.
#'
#' @seealso [presetUniDecParam()] for starting settings.
#'
#' @references
#' Marty MT, Baldwin AJ, Marklund EG, Hochberg GKA, Benesch JLP,
#' Robinson CV (2015). Bayesian deconvolution of mass and ion mobility
#' spectra: from binary interactions to polydisperse ensembles.
#' *Analytical Chemistry*, 87(8), 4370-4376.
#' \doi{10.1021/acs.analchem.5b00140}
#'
#' @examples
#' file <- system.file("extdata", "groel.txt", package = "unidecr")
#' raw <- read.delim(file, skip = 7)
#' p <- UniDecParam(mzRange = c(10600, 13100), backgroundWidth = 100)
#' s <- suggestPeakWidth(raw, p)
#' s
#'
#' ## Check the suggestion, then pass it on
#' p <- UniDecParam(mzRange = c(10600, 13100), backgroundWidth = 100,
#'     chargeRange = c(50, 90), massRange = c(1e5, 2e6),
#'     massBinSize = 100, peakWindow = 50000,
#'     peakWidth = s$peakWidth, peakShape = s$peakShape)
#' massPeaks(deconvoluteUniDec(raw, p))[, c("mass", "dScore")]
#'
#' @name suggestPeakWidth
NULL

#' @rdname suggestPeakWidth
#'
#' @exportMethod suggestPeakWidth
setMethod("suggestPeakWidth", c("Spectra", "UniDecParam"), function(object,
    param, preprocess = TRUE, ...) {
    chkDots(...)
    .checkFlag(preprocess, "preprocess")
    if (preprocess && .hasUniDecPreprocessing(object))
        warning("the spectra already have UniDec preprocessing queued ",
            "(preprocessUniDec()); use 'preprocess = FALSE' to run it ",
            "only once")
    pks <- as.list(peaksData(object, columns = c("mz", "intensity")))
    .checkNotEmpty(pks)
    .checkCentroided(object$centroided)
    config <- .paramToConfig(param)
    res <- lapply(pks, function(x) {
        x <- if (preprocess) .preprocessPeaks(x, config,
            smoothMethod = param@smoothMethod,
            backgroundMethod = param@backgroundMethod)
            else .checkPeaksMatrix(x)
        .suggestWidthOne(x)
    })
    res <- if (length(res)) do.call(rbind, res) else
        .widthRow("noPeak")[0L, ]
    .warnWidthStatus(res)
    DataFrame(spectrumIndex = seq_along(pks), res)
})

#' @rdname suggestPeakWidth
setMethod("suggestPeakWidth", c("matrix", "UniDecParam"), function(object,
    param, ...) {
    suggestPeakWidth(.asOneSpectrum(object), param, ...)
})

#' @rdname suggestPeakWidth
setMethod("suggestPeakWidth", c("data.frame", "UniDecParam"),
    function(object, param, ...) {
    suggestPeakWidth(.asOneSpectrum(object), param, ...)
})

## Limits behind the status: lowest R squared of an accepted fit, largest
## accepted ratio of the widest to the narrowest tall peak, and the
## height of a tall peak relative to the maximum. On UniDec's example
## spectra the accepted fits reach 0.97 or more and the ratio stays below
## 2, except for GroEL HCD, whose peaks differ 25-fold in width.
.WIDTH_MIN_R2 <- 0.9
.WIDTH_MAX_RATIO <- 3
.WIDTH_TALL <- 0.25

## One row of the result.
.widthRow <- function(status, mz = NA_real_, fit = NULL,
    widths = numeric()) {
    ok <- status == "ok"
    has <- length(widths) > 0L
    data.frame(
        peakWidth = if (ok) round(fit$width, 5) else NA_real_,
        peakShape = if (ok) fit$shape else NA_character_,
        status = status, mz = mz,
        rSquared = if (is.null(fit)) NA_real_ else fit$rsquared,
        medianWidth = if (has) stats::median(widths) else NA_real_,
        minWidth = if (has) min(widths) else NA_real_,
        maxWidth = if (has) max(widths) else NA_real_)
}

## Suggestion for one preprocessed spectrum (matrix mz, intensity).
.suggestWidthOne <- function(x) {
    if (nrow(x) < 2L || max(x[, 2L]) <= 0)
        return(.widthRow("noPeak"))
    mz <- unname(x[which.max(x[, 2L]), 1L])
    widths <- .halfHeightWidths(x)
    fit <- .autoPeakWidth(x)
    status <- if (is.null(fit) || fit$rsquared < .WIDTH_MIN_R2) "poorFit"
        else if (length(widths) &&
            max(widths) > .WIDTH_MAX_RATIO * min(widths)) "widthsDiffer"
        else "ok"
    .widthRow(status, mz, fit, widths)
}

## One warning per kind of problem, with the spectra it concerns.
.warnWidthStatus <- function(res) {
    why <- c(
        poorFit = "the tallest peak could not be fitted well",
        widthsDiffer = "the tall peaks have very different widths",
        noPeak = "no peak was found")
    for (s in names(why)) {
        i <- which(res$status == s)
        if (!length(i))
            next
        shown <- paste(utils::head(i, 5L), collapse = ", ")
        if (length(i) > 5L)
            shown <- paste(shown, "and", length(i) - 5L, "more")
        warning("no peak width suggested for spectrum ", shown, ": ", why[[s]],
            if (s != "noPeak") "; see 'medianWidth' and ?suggestPeakWidth",
            call. = FALSE)
    }
    invisible(NULL)
}

## Port of auto_peak_width(): fit the three shapes to the tallest peak
## and keep the best. Returns NULL if there is nothing to fit, else a
## list with width, shape and rsquared.
##
## UniDec means to take half the distance to the next peak on either
## side, but the first point of the autocorrelation that it searches
## always counts as a peak. Its window then falls back to the whole
## distance and holds the flanks of the neighbouring peaks, which can
## spoil the fit (ADH example spectrum). So a poor fit is repeated with
## half the distance, and the better one is kept.
.autoPeakWidth <- function(x) {
    lag <- .autocorrPeaks(x)
    best <- .fitShapes(.isolatePeak(x, lag))
    if (length(lag) > 1L && (is.null(best) ||
        best$rsquared < .WIDTH_MIN_R2)) {
        again <- .fitShapes(.pointsAround(x, lag[2L] / 2))
        if (is.null(best) || (!is.null(again) &&
            again$rsquared > best$rsquared))
            best <- again
    }
    best
}

## Points closer than `w` to the tallest peak.
.pointsAround <- function(x, w) {
    x[abs(x[, 1L] - x[which.max(x[, 2L]), 1L]) < w, , drop = FALSE]
}

## UniDec's window around the tallest peak: half the first
## autocorrelation distance or, if this holds fewer than six points, the
## whole first and then the second distance.
.isolatePeak <- function(x, lag = .autocorrPeaks(x)) {
    iso <- x[0L, , drop = FALSE]
    for (w in c(lag[1L] / 2, lag[c(1L, 2L)])) {
        if (!is.na(w) && nrow(iso) < 6L)
            iso <- .pointsAround(x, w)
    }
    iso
}

## Fit the three shapes to the points `iso`; the best one, and in `sse`
## the squared errors of all three. NULL without six points or without
## any signal above the background.
.fitShapes <- function(iso) {
    if (nrow(iso) < 6L || min(iso[, 2L]) == max(iso[, 2L]))
        return(NULL)
    fits <- vapply(seq_along(.PEAK_SHAPES), function(k)
        .fitPeak(iso[, 1L], iso[, 2L], k), numeric(2L))
    sse <- unname(fits["sse", ])
    k <- which.min(sse)
    list(width = fits[["width", k]], shape = .PEAK_SHAPES[k],
        rsquared = 1 - sse[k] / sum((iso[, 2L] - mean(iso[, 2L]))^2),
        sse = sse)
}

## Port of autocorr(): distances (m/z) of the peaks in the
## autocorrelation, in increasing order. The m/z step is the mean step
## around the tallest peak. UniDec compares the lags with one step in
## floating point, so rounding decides whether the first lag counts;
## here it never does, which gives the same window.
.autocorrPeaks <- function(x) {
    y <- x[, 2L]
    n <- length(y)
    m <- stats::nextn(2L * n - 1L, c(2L, 3L, 5L))
    pad <- numeric(m - n)
    corr <- Re(stats::fft(stats::fft(c(y, pad)) *
        stats::fft(c(rev(y), pad)), inverse = TRUE)) / m
    ## The central n values, as fftconvolve(mode = "same").
    corr <- corr[(n - 1L) %/% 2L + seq_len(n)]
    if (max(corr) <= 0)
        return(numeric())
    corr <- corr / max(corr)
    top <- which.max(y) - 1L
    cut <- seq_len(n) > trunc(max(top - n / 10, 0)) &
        seq_len(n) <= trunc(min(n - 1, top + n / 10))
    if (sum(cut) < 20L)
        cut <- rep(TRUE, n)
    lag <- seq_len(n) - which.max(corr)
    pk <- .peakDetectUniDec(cbind(lag, corr)[lag > 1L, , drop = FALSE],
        window = 10, threshold = 0, norm = 1)
    pk$mass * mean(diff(x[cut, 1L]))
}

## UniDec's peak shapes for the fit, with area `p[3]` (approximately)
## and background `p[4]`; `p[1]` is the full width at half maximum and
## `p[2]` the centre.
.fitShape <- function(x, p, shape) {
    d <- x - p[2L]
    if (shape == 1L) {
        s <- p[1L] / 2.35482
        return(p[3L] / (s * sqrt(2 * pi)) * exp(-d^2 / (2 * s^2)) + p[4L])
    }
    h2 <- (p[1L] / 2)^2
    if (shape == 2L)
        return(p[3L] * p[1L] / (2 * pi) / (d^2 + h2) + p[4L])
    ## Gaussian below the centre, Lorentzian above it.
    s <- p[1L] / (2 * sqrt(2 * log(2)))
    y <- ifelse(d > 0, h2 / (d^2 + h2), exp(-d^2 / (2 * s^2)))
    y * 2 * p[3L] / (pi * p[1L]) / 0.83723895067 + p[4L]
}

## Port of isolated_peak_fit(): least-squares fit of one shape, with
## UniDec's starting values. UniDec uses SciPy's curve_fit() and returns
## a flat line where width, area or background turn negative, which can
## stop the search away from the best fit; here these are bounds, so the
## error is never larger. Works on scaled data, where all parameters are
## of order 1. Returns width and sum of squared errors.
.fitPeak <- function(x, y, shape) {
    w <- y - min(y)
    x0 <- x[which.max(y)]
    s0 <- sqrt(sum(w * (x - sum(w * x) / sum(w))^2) / sum(w))
    top <- max(y)
    u <- (x - x0) / s0
    v <- y / top
    start <- c(1, 0, 1, min(v))
    for (i in seq_len(2L))
        start[3L] <- start[3L] / max(.fitShape(u, start, shape))
    fit <- stats::nlminb(start,
        function(p) sum((v - .fitShape(u, p, shape))^2),
        lower = c(1e-6, -Inf, 0, 0),
        control = list(eval.max = 2000L, iter.max = 1000L,
            rel.tol = 1e-13))
    c(width = fit$par[1L] * s0, sse = fit$objective * top^2)
}

## Widths at half height of all tall peaks, with linear interpolation
## between data points. Peaks cut off by the end of the data are left
## out.
.halfHeightWidths <- function(x, tall = .WIDTH_TALL) {
    y <- x[, 2L]
    pk <- .peakDetectUniDec(x, window = 10, threshold = tall, norm = 1)
    w <- vapply(match(pk$mass, x[, 1L]), function(i) {
        half <- y[i] / 2
        l <- .fallsTo(y, i, half, -1L)
        r <- .fallsTo(y, i, half, 1L)
        if (is.na(l) || is.na(r))
            return(NA_real_)
        cross <- function(out, inn) x[out, 1L] + (half - y[out]) /
            (y[inn] - y[out]) * (x[inn, 1L] - x[out, 1L])
        cross(r, r - 1L) - cross(l, l + 1L)
    }, numeric(1L))
    unname(w[!is.na(w)])
}

## Position of the first point of `y` at or below `level`, from `i`
## upwards (`by` 1) or downwards (`by` -1); NA if there is none. Looks at
## stretches of growing length, so that a narrow peak costs little.
.fallsTo <- function(y, i, level, by) {
    end <- if (by > 0L) length(y) else 1L
    size <- 32L
    while (i != end) {
        size <- 2L * size
        at <- seq.int(i, by = by, length.out = min(abs(end - i) + 1L, size))
        hit <- match(TRUE, y[at] <= level)
        if (!is.na(hit))
            return(at[hit])
        i <- at[length(at)]
    }
    NA_integer_
}
