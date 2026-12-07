## Preprocessing of a 1D spectrum before deconvolution: a port of Python
## UniDec's tools.dataprep() (UniDec v.9.0.2, unidec/tools.py) to R.
##
## Python UniDec runs all preprocessing in Python (NumPy, SciPy); only the
## deconvolution itself runs in its C core. These functions reproduce the
## Python steps one by one, in the same order and with the same edge
## handling, so that unidecr hands the core the same spectrum as Python
## UniDec does (parity, D-012). UniDec's C file UD_dataproc.c is not used:
## its steps run in a different order with different maths.
##
## Every function takes and returns a peaks matrix: a two-column numeric
## matrix with columns "mz" and "intensity", m/z in increasing order.
##
## Phase 1 (this file) covers the steps that the parity reference spectra
## use: crop, background subtraction, normalisation, intensity threshold
## and the final clean-up. Settings that switch on other steps stop with
## an error until those steps are ported (phase 2), so that unidecr never
## silently ignores a setting.

#' Preprocess a spectrum as Python UniDec does
#'
#' Internal. Runs UniDec's 1D preprocessing on one spectrum, in the order
#' of `tools.dataprep()`: crop, background subtraction, normalisation,
#' intensity threshold, removal of inner zeros and merging of duplicate
#' m/z values.
#'
#' @param x peaks matrix: numeric matrix with columns `mz` and
#'     `intensity`, m/z in increasing order.
#'
#' @param config named `list` of UniDec configuration keywords (as read
#'     by `.readUniDecConfig()`). Keywords not given take UniDec's
#'     defaults.
#'
#' @return The preprocessed peaks matrix.
#'
#' @noRd
.preprocessUniDec <- function(x, config = list()) {
    x <- .checkPeaksMatrix(x)
    cfg <- .preprocessConfig(config)
    .stopIfNotPorted(cfg)

    ## Crop. An empty bound means the raw data's extreme, as in
    ## Python UniDec's process_data().
    minmz <- if (is.na(cfg$minmz)) min(x[, "mz"]) else cfg$minmz
    maxmz <- if (is.na(cfg$maxmz)) max(x[, "mz"]) else cfg$maxmz
    x <- .cropMz(x, minmz, maxmz)
    if (!nrow(x))
        stop("no data points between m/z ", minmz, " and ", maxmz)

    ## Background subtraction; runs only if subbuff is not 0.
    if (cfg$subbuff != 0)
        x <- .subtractBackground(x, method = "unidec",
            subtype = cfg$subtype, subbuff = abs(cfg$subbuff))

    ## Normalisation to a maximum of 1.
    if (cfg$datanorm == 1)
        x <- .normalizeIntensity(x)

    ## Intensity threshold. With a threshold of 0 this still sets
    ## negative intensities to 0.
    x <- .thresholdIntensity(x, if (cfg$intthresh > 0) cfg$intthresh else 0)

    ## Clean-up.
    if (cfg$linflag == 2)
        x <- .removeMiddleZeros(x)
    .removeDuplicateMz(x)
}

## UniDec's defaults for the preprocessing keywords
## (unidec/modules/unidecstructure.py, v.9.0.2).
.UNIDEC_PREP_DEFAULTS <- list(minmz = NA_real_, maxmz = NA_real_,
    smashflag = 0, detectoreffva = 0, smooth = 0, mzbins = 0, linflag = 2,
    subtype = 2, subbuff = 0, reductionpercent = 0, datanorm = 1,
    intthresh = 0, isomode = 0)

## Fill in defaults and check the types of the preprocessing keywords.
.preprocessConfig <- function(config) {
    if (!is.list(config))
        stop("'config' must be a named list")
    cfg <- .UNIDEC_PREP_DEFAULTS
    given <- intersect(names(config), names(cfg))
    cfg[given] <- config[given]
    for (k in names(cfg)) {
        v <- cfg[[k]]
        ## UniDec leaves an unset m/z bound as an empty string.
        if (k %in% c("minmz", "maxmz") &&
            (is.null(v) || (is.character(v) && !nzchar(v))))
            v <- NA_real_
        v <- suppressWarnings(as.numeric(v))
        if (length(v) != 1L || (is.na(v) && !k %in% c("minmz", "maxmz")))
            stop("configuration keyword '", k, "' must be a single number")
        cfg[[k]] <- v
    }
    cfg
}

## Stop for settings whose steps are not ported yet (phase 2).
.stopIfNotPorted <- function(cfg) {
    todo <- c(smashflag = cfg$smashflag == 1,
        detectoreffva = cfg$detectoreffva != 0,
        smooth = cfg$smooth > 0,
        mzbins = cfg$mzbins > 0,
        reductionpercent = cfg$reductionpercent != 0,
        isomode = cfg$isomode != 0)
    if (any(todo))
        stop("not implemented yet in unidecr: ",
            paste(names(todo)[todo], collapse = ", "),
            "; set to UniDec's default to run")
    if (cfg$subbuff != 0 && !cfg$subtype %in% c(0, 1, 2, 3))
        stop("background subtraction subtype ", cfg$subtype,
            " is not implemented yet in unidecr")
    invisible(TRUE)
}

.checkPeaksMatrix <- function(x) {
    if (is.data.frame(x))
        x <- as.matrix(x)
    if (!is.matrix(x) || !is.numeric(x) || ncol(x) != 2L)
        stop("'x' must be a numeric matrix with two columns ",
            "(m/z, intensity)")
    colnames(x) <- c("mz", "intensity")
    if (anyNA(x) || !all(is.finite(x)))
        stop("'x' must not contain missing or infinite values")
    if (is.unsorted(x[, "mz"]))
        stop("m/z values must be in increasing order")
    x
}

## Keep points with minmz <= m/z <= maxmz (both bounds included), as
## Python UniDec's datachop().
.cropMz <- function(x, minmz, maxmz) {
    x[MsCoreUtils::between(x[, "mz"], c(minmz, maxmz)), , drop = FALSE]
}

#' Subtract a background from the intensities
#'
#' Internal. `method = "unidec"` runs UniDec's background subtraction,
#' chosen by `subtype` as in UniDec's configuration:
#' - 0: subtract the lowest intensity;
#' - 1: subtract a straight line between the mean of the first and the
#'   last `subbuff` points (datasimpsub; like UniDec, the mean at the end
#'   leaves out the very last point);
#' - 2: minimum of a moving window of `subbuff` points on either side,
#'   smoothed with a Gaussian filter of width `2 * subbuff` points, then
#'   subtracted (datacompsub, UniDec's default);
#' - 3: subtract `subbuff` times the maximum intensity and set negative
#'   intensities to 0 (intensitythresh_sub).
#'
#' Subtypes 4 and 5 and the MsCoreUtils baseline methods follow.
#'
#' @noRd
.subtractBackground <- function(x, method = "unidec", subtype = 2,
    subbuff) {
    method <- match.arg(method)
    y <- x[, "intensity"]
    n <- length(y)
    y <- switch(as.character(subtype),
        "0" = y - min(y),
        "1" = {
            b <- as.integer(subbuff)
            if (b < 1L || b >= n)
                stop("'subbuff' must be between 1 and the number of ",
                    "points - 1 for subtype 1")
            front <- mean(y[seq_len(b)])
            back <- mean(y[(n - b):(n - 1L)])
            y - (front + (back - front) / n * (seq_len(n) - 1))
        },
        "2" = y - .gaussianFilter1d(.runningMinimum(y, subbuff),
            2 * subbuff),
        "3" = {
            y <- y - subbuff * max(y)
            y[y < 0] <- 0
            y
        },
        stop("background subtraction subtype ", subtype,
            " is not implemented yet in unidecr"))
    x[, "intensity"] <- y
    x
}

## Minimum of y in a window around each point, as Python UniDec's
## datacompsub(): for 0-based index i, the window is
## y[int(max(0, i - b)):int(min(i + b, n))], the upper end excluded.
## In offsets from i that is -ceiling(b) to floor(b) - 1.
.runningMinimum <- function(y, b) {
    lo <- -ceiling(b)
    hi <- floor(b) - 1
    if (hi < 0)
        stop("'subbuff' must be at least 1")
    n <- length(y)
    pad <- c(rep(Inf, -lo), y, rep(Inf, hi))
    res <- rep(Inf, n)
    for (off in lo:hi)
        res <- pmin(res, pad[seq_len(n) - lo + off])
    res
}

## One-dimensional Gaussian filter, a port of SciPy's
## scipy.ndimage.gaussian_filter1d() with its defaults: the kernel is
## cut at 4 standard deviations (radius = int(4 * sigma + 0.5) points)
## and normalised to sum 1; beyond the ends the data are mirrored
## ("reflect" mode: d c b a | a b c d | d c b a). `sigma` is in points.
.gaussianFilter1d <- function(y, sigma, truncate = 4) {
    n <- length(y)
    if (!n || sigma <= 0)
        return(as.numeric(y))
    radius <- as.integer(truncate * sigma + 0.5)
    k <- seq(-radius, radius)
    w <- exp(-0.5 / sigma^2 * k^2)
    w <- w / sum(w)
    ## Mirror indices (0-based), valid for any distance from the ends.
    j <- seq(-radius, n - 1L + radius) %% (2L * n)
    j[j >= n] <- 2L * n - 1L - j[j >= n]
    yy <- stats::filter(y[j + 1L], w, method = "convolution", sides = 2L)
    as.numeric(yy[radius + seq_len(n)])
}

## Divide by the largest intensity, unless it is 0 (normalize()).
.normalizeIntensity <- function(x) {
    m <- max(x[, "intensity"])
    if (m != 0)
        x[, "intensity"] <- x[, "intensity"] / m
    x
}

## Set intensities strictly below `threshold` to 0 (intensitythresh()).
.thresholdIntensity <- function(x, threshold = 0) {
    x[x[, "intensity"] < threshold, "intensity"] <- 0
    x
}

## Drop zeros that have a zero on both sides; the first and the last
## point always stay (remove_middle_zeros()).
.removeMiddleZeros <- function(x) {
    n <- nrow(x)
    if (n < 3L)
        return(x)
    nz <- x[, "intensity"] != 0
    keep <- c(TRUE, nz[-c(1L, n)] | nz[-c(n - 1L, n)] | nz[-c(1L, 2L)],
        TRUE)
    x[keep, , drop = FALSE]
}

## Merge points whose m/z is equal in single precision, summing their
## intensities (removeduplicates()). Without duplicates the data are
## returned unchanged; with duplicates, m/z are the single-precision
## values, as in UniDec.
.removeDuplicateMz <- function(x) {
    mz32 <- .asSingle(x[, "mz"])
    if (!anyDuplicated(mz32))
        return(x)
    u <- sort(unique(mz32))
    int <- vapply(split(x[, "intensity"], factor(mz32, levels = u)), sum,
        numeric(1), USE.NAMES = FALSE)
    cbind(mz = u, intensity = int)
}

## Round doubles to the nearest single-precision (float32) value. R has
## no float type; writing 4-byte reals and reading them back performs
## exactly that rounding.
.asSingle <- function(x) {
    readBin(writeBin(as.double(x), raw(), size = 4L), "double", size = 4L,
        n = length(x))
}

#' Read a UniDec configuration file
#'
#' Internal. Reads a `_conf.dat` file as UniDec writes it, one
#' `keyword value` pair per line. Values that parse as numbers become
#' numbers; the rest stay strings.
#'
#' @noRd
.readUniDecConfig <- function(file) {
    lines <- readLines(file, warn = FALSE)
    lines <- trimws(lines)
    lines <- lines[nzchar(lines)]
    key <- sub("\\s.*$", "", lines)
    val <- trimws(substring(lines, nchar(key) + 1L))
    out <- lapply(val, function(v) {
        num <- suppressWarnings(as.numeric(v))
        if (is.na(num)) v else num
    })
    names(out) <- key
    out[!duplicated(key, fromLast = TRUE)]
}
