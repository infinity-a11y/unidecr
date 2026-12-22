## Code copied from: UniDec v.9.0.2 (Python, ported to R; license in
## inst/COPYRIGHTS). Assisted-by: Claude
##
## Preprocessing steps that the parity spectra leave off: smash,
## detector efficiency, smoothing, linearisation, data reduction and the
## background subtypes 4 and 5. Ports of the Python functions of
## unidec/tools.py (UniDec v.9.0.2) named in each comment, plus the
## MsCoreUtils smoothers as non-UniDec alternatives. All functions take
## and return a peaks matrix (columns "mz" and "intensity").

## Set intensities to 0 for centre - width < m/z < centre + width (both
## ends excluded), as smash().
.smashMz <- function(x, centre, width) {
    inside <- x[, "mz"] > centre - width & x[, "mz"] < centre + width
    x[inside, "intensity"] <- 0
    x
}

## Divide by the detection efficiency of a TOF detector,
## 1 - exp(-1620 * (va / mz)^1.75), as detectoreff(). `va` is the
## acceleration voltage in UniDec's units (kV).
.correctDetectorEfficiency <- function(x, va) {
    eff <- 1 - exp(-1620 * (va / x[, "mz"])^1.75)
    x[, "intensity"] <- x[, "intensity"] / eff
    x
}

#' Smooth the intensities
#'
#' Internal. `method = "gaussian"` (the default) is UniDec's smoothing
#' (gsmooth()): a Gaussian filter with standard deviation `sigma` points,
#' SciPy's edge handling. The other methods are not part of UniDec: they
#' use [MsCoreUtils::smooth()] with the moving-average, weighted
#' moving-average or Savitzky-Golay coefficients of
#' [MsCoreUtils::coefMA()], [MsCoreUtils::coefWMA()] and
#' [MsCoreUtils::coefSG()], over `2 * halfWindowSize + 1` points.
#'
#' @noRd
.smoothIntensity <- function(x, method = c("gaussian", "MovingAverage",
    "WeightedMovingAverage", "SavitzkyGolay"), sigma = 1,
    halfWindowSize = 2L, polynomialOrder = 3L) {
    method <- match.arg(method)
    y <- x[, "intensity"]
    x[, "intensity"] <- switch(method,
        gaussian = .gaussianFilter1d(y, sigma),
        MovingAverage = MsCoreUtils::smooth(y,
            MsCoreUtils::coefMA(halfWindowSize)),
        WeightedMovingAverage = MsCoreUtils::smooth(y,
            MsCoreUtils::coefWMA(halfWindowSize)),
        SavitzkyGolay = MsCoreUtils::smooth(y,
            MsCoreUtils::coefSG(halfWindowSize, polynomialOrder)))
    x
}

#' Put a spectrum on a regular m/z axis
#'
#' Internal. Port of linearize() and nonlinearize(). `linflag` chooses
#' the axis and how intensities move onto it:
#' - 0: even spacing `binsize`; each point's intensity is split between
#'   the two nearest axis points in proportion to distance (lintegrate);
#' - 1: constant resolution, the spacing grows with m/z (first spacing
#'   `binsize`); split as for 0;
#' - 2: no new axis: the mean of every `binsize` consecutive points, m/z
#'   and intensity (nonlinearize);
#' - 3: even spacing, linear interpolation, 0 outside the data
#'   (linterpolate);
#' - 4: constant resolution, interpolation as for 3.
#'
#' @noRd
.linearizeMz <- function(x, binsize, linflag) {
    if (linflag == 2)
        return(.compressPoints(x, binsize))
    n <- nrow(x)
    if (n <= 1L)
        return(x)
    first <- ceiling(x[1L, "mz"] / binsize) * binsize
    last <- floor(x[n, "mz"] / binsize) * binsize
    axis <- if (linflag %in% c(0, 3)) .arange(first, last, binsize)
        else .nonlinearAxis(first, last, first / binsize)
    y <- if (linflag < 2) .integrateOnAxis(x, axis)
        else stats::approx(x[, "mz"], x[, "intensity"], xout = axis,
            yleft = 0, yright = 0, ties = "ordered")$y
    cbind(mz = axis, intensity = y)
}

## NumPy's arange(start, stop, step) for floating-point arguments:
## ceiling((stop - start) / step) values start + i * delta, where delta
## is (start + step) - start, as NumPy computes it.
.arange <- function(start, stop, step) {
    n <- ceiling((stop - start) / step)
    if (is.na(n) || n <= 0)
        return(numeric())
    delta <- (start + step) - start
    start + (seq_len(n) - 1) * delta
}

## Axis with constant resolution: each value is the previous one times
## (1 + 1 / res), from start while below end (nonlinear_axis()).
.nonlinearAxis <- function(start, end, res) {
    out <- numeric(max(16L, ceiling(log(end / start) * res) + 2L))
    k <- 1L
    i <- start
    out[k] <- i
    i <- i + i / res
    while (i < end) {
        k <- k + 1L
        if (k > length(out))
            out <- c(out, numeric(length(out)))
        out[k] <- i
        i <- i + i / res
    }
    out[seq_len(k)]
}

## Move each point's intensity onto the axis (lintegrate(), not its fast
## mode). Points outside the open interval (axis[1], axis[n]) are
## dropped. The nearest axis point (ties go to the higher one) gets
## (1 - f) of the intensity and its neighbour towards the point gets f,
## where f is the relative distance between the two.
.integrateOnAxis <- function(x, axis) {
    l2 <- length(axis)
    out <- numeric(l2)
    if (!l2)
        return(out)
    mz <- x[, "mz"]
    y <- x[, "intensity"]
    use <- mz > axis[1L] & mz < axis[l2]
    mz <- mz[use]
    y <- y[use]
    ## bisect_left(): number of axis values below mz (0-based index).
    i <- findInterval(mz, axis, left.open = TRUE)
    i <- pmin(pmax(i, 1L), l2 - 1L)
    ## nearest(): step back when the lower neighbour is strictly closer.
    back <- abs(axis[i + 1L] - mz) > abs(axis[i] - mz)
    idx <- ifelse(back, i, i + 1L)
    exact <- axis[idx] == mz
    up <- !exact & axis[idx] < mz & idx < l2
    down <- !exact & axis[idx] > mz & idx > 1L
    idx2 <- idx + ifelse(up, 1L, -1L)
    f <- (mz - axis[idx]) / (axis[pmax(pmin(idx2, l2), 1L)] - axis[idx])
    split <- up | down
    w1 <- ifelse(exact, y, ifelse(split, (1 - f) * y, 0))
    w2 <- ifelse(split, f * y, 0)
    s1 <- rowsum(w1, idx, reorder = TRUE)
    out[as.integer(rownames(s1))] <- s1[, 1L]
    if (any(split)) {
        s2 <- rowsum(w2[split], idx2[split], reorder = TRUE)
        j <- as.integer(rownames(s2))
        out[j] <- out[j] + s2[, 1L]
    }
    out
}

## Mean of every `n` consecutive points, the last group possibly
## shorter (nonlinearize()).
.compressPoints <- function(x, n) {
    n <- as.integer(n)
    if (n < 1L)
        stop("'mzBinSize' (mzbins) must be at least 1 when 'linFlag' is 2")
    g <- (seq_len(nrow(x)) - 1L) %/% n
    s <- rowsum(x, g, reorder = TRUE) / as.vector(table(g))
    rownames(s) <- NULL
    s
}

## Set to 0 every intensity below the value at the rounded
## `percent` % position of the sorted intensities (remove_noise()).
.reduceData <- function(x, percent) {
    n <- nrow(x)
    index <- round(n * percent / 100)
    if (index >= n)
        stop("'reductionpercent' must be below 100")
    cutoff <- sort(x[, "intensity"])[index + 1L]
    .thresholdIntensity(x, cutoff)
}

## Position and value of the minimum in consecutive m/z windows of width
## w, both window ends included (calc_local_mins()).
.localMinima <- function(x, w) {
    mz <- x[, "mz"]
    y <- x[, "intensity"]
    starts <- .arange(min(mz), max(mz), w)
    first <- findInterval(starts, mz, left.open = TRUE) + 1L
    last <- findInterval(starts + w, mz)
    out <- matrix(NA_real_, length(starts), 2L,
        dimnames = list(NULL, c("mz", "intensity")))
    for (k in seq_along(starts)) {
        if (first[k] > last[k])
            stop("an m/z window of width ", w, " holds no data points; ",
                "use a wider window")
        j <- first[k] - 1L + which.min(y[first[k]:last[k]])
        out[k, ] <- c(mz[j], y[j])
    }
    out
}

## NumPy's polyfit(): least squares on the Vandermonde matrix with
## columns scaled to unit norm, solved by SVD with rcond = n * eps.
## Coefficients highest power first.
.polyfit <- function(x, y, deg) {
    deg <- as.integer(deg)
    lhs <- outer(x, deg:0, `^`)
    scale <- sqrt(colSums(lhs * lhs))
    lhs <- sweep(lhs, 2L, scale, `/`)
    s <- svd(lhs)
    keep <- s$d > length(x) * .Machine$double.eps * max(s$d)
    c <- s$v[, keep, drop = FALSE] %*%
        ((t(s$u[, keep, drop = FALSE]) %*% y) / s$d[keep])
    as.vector(c) / scale
}

## NumPy's polyval(): Horner's scheme, coefficients highest power first.
.polyval <- function(p, x) {
    y <- numeric(length(x))
    for (pk in p)
        y <- y * x + pk
    y
}

## Background subtype 4 (polynomial_background_subtract() with
## width 20 and cutoff 0.25): returns the new intensities.
.polynomialBackground <- function(x, order, width = 20, cutoff = 0.25) {
    startMax <- max(x[, "intensity"])
    md <- .localMinima(x, width)
    rel <- function(d, co) {
        fit <- .polyval(co, d[, 1L])
        (d[, 2L] - fit) / fit
    }
    sse <- rel(md, .polyfit(md[, 1L], md[, 2L], order))
    good <- !is.na(sse) & sse < cutoff
    bad <- !good
    nbad <- sum(bad)
    gd <- md[good, , drop = FALSE]
    while (nbad > 1L) {
        sse <- rel(gd, .polyfit(gd[, 1L], gd[, 2L], order))
        good <- !is.na(sse) & sse < cutoff
        nbad <- sum(!is.na(sse) & sse >= cutoff)
        gd <- gd[good, , drop = FALSE]
    }
    co <- .polyfit(gd[, 1L], gd[, 2L], order)
    bg <- pmin(pmax(.polyval(co, x[, "mz"]), 0), startMax)
    pmin(pmax(x[, "intensity"] - bg, 0), startMax)
}

## Savitzky-Golay coefficients for the centre of a window (SciPy's
## savgol_coeffs(), use = "conv"; symmetric, so the order does not
## matter): minimum-norm least-squares solution of A c = e1.
.savgolCoeffs <- function(window, order) {
    half <- window %/% 2L
    A <- outer(0:order, seq(half, -half), function(p, t) t^p)
    e <- c(1, numeric(order))
    as.vector(t(A) %*% solve(A %*% t(A), e))
}

## SciPy's savgol_filter(y, window, order) with mode "interp": the
## filter in the interior; the first and last window / 2 points come
## from a polynomial fitted to the first or last `window` points.
.savgolFilter <- function(y, window, order) {
    n <- length(y)
    if (window > n)
        stop("the Savitzky-Golay window is longer than the data")
    half <- window %/% 2L
    co <- .savgolCoeffs(window, order)
    out <- as.numeric(stats::filter(y, co, method = "convolution",
        sides = 2L))
    if (half < 1L)
        return(out)
    t <- seq_len(window) - 1
    pl <- .polyfit(t, y[seq_len(window)], order)
    out[seq_len(half)] <- .polyval(pl, t[seq_len(half)])
    pr <- .polyfit(t, y[(n - window + 1L):n], order)
    tr <- seq(window - half, window - 1)
    out[(n - half + 1L):n] <- .polyval(pr, tr)
    out
}

## UniDec's savgol() helper: shrinks the order for short data and makes
## the window odd.
.savgolUniDec <- function(y, window = NULL, order = 2) {
    n <- length(y)
    if (n < 2L)
        return(y)
    if (n < order * 2 + 1) {
        order <- round((n - 1) / 2)
        window <- NULL
    }
    window <- if (is.null(window) || window < order) order * 2 + 1
        else round((window - 1) / 2) * 2 + 1
    .savgolFilter(y, as.integer(window), as.integer(order))
}

## Background subtype 5 (savgol_background_subtract() with cutoff 0.25):
## returns the new intensities. Like UniDec, the data are smoothed
## first, and the result is the smoothed data minus the background.
.savgolBackground <- function(x, width, cutoff = 0.25) {
    startMax <- max(x[, "intensity"])
    order <- 2
    win <- order * 2 + 1
    x[, "intensity"] <- .savgolUniDec(x[, "intensity"], win, order)
    md <- .localMinima(x, width)
    ## UniDec keeps the end points unless their m/z or intensity already
    ## occurs anywhere in the minima (NumPy's `in` on arrays).
    fp <- x[1L, ]
    lp <- x[nrow(x), ]
    if (!any(md[, 1L] == fp[1L] | md[, 2L] == fp[2L]))
        md <- rbind(fp, md)
    if (!any(md[, 1L] == lp[1L] | md[, 2L] == lp[2L]))
        md <- rbind(md, lp)
    rel <- function(d) {
        s <- .savgolUniDec(d[, 2L], win, order)
        (d[, 2L] - s) / s
    }
    ends <- function(v, value) {
        v[c(1L, length(v))] <- value
        v
    }
    sse <- rel(md)
    good <- ends(!is.na(sse) & sse < cutoff, TRUE)
    bad <- ends(!good, FALSE)
    nbad <- sum(bad)
    gd <- md[good, , drop = FALSE]
    while (nbad > 1L && nrow(gd) > win) {
        sse <- rel(gd)
        good <- ends(!is.na(sse) & sse < cutoff, TRUE)
        bad <- ends(!is.na(sse) & sse >= cutoff, FALSE)
        nbad <- sum(bad)
        gd <- gd[good, , drop = FALSE]
    }
    s <- .savgolUniDec(gd[, 2L], win, order)
    bg <- .interpExtrapolate(gd[, 1L], s, x[, "mz"])
    bg <- .savgolUniDec(bg, win, order)
    bg <- pmin(pmax(bg, 0), startMax)
    pmin(pmax(x[, "intensity"] - bg, 0), startMax)
}

## Linear interpolation that extends the first and last segments beyond
## the data (SciPy's interp1d with fill_value = "extrapolate"). As in
## SciPy, x is sorted stably and each point is placed with a left-sided
## search, so at a repeated x the first of the repeats is used.
.interpExtrapolate <- function(x, y, xout) {
    o <- order(x, method = "radix")
    x <- x[o]
    y <- y[o]
    hi <- findInterval(xout, x, left.open = TRUE) + 1L
    hi <- pmin(pmax(hi, 2L), length(x))
    lo <- hi - 1L
    (y[hi] - y[lo]) / (x[hi] - x[lo]) * (xout - x[lo]) + y[lo]
}
