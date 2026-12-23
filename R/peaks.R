## Code copied from: UniDec v.9.0.2 (Python, ported to R; license in
## inst/COPYRIGHTS). Assisted-by: Claude
##
## Peak picking and peak scores on the deconvolved mass distribution: a
## port of Python UniDec's pick_peaks(), peakdetect(), setup_peaks(),
## peaks_error_FWHM(), dscore(), autointegrate(), peaks_error_mean() and
## the average charges of export_params() (UniDec v.9.0.2,
## unidec/engine.py and unidec/tools.py) to R.
##
## Python UniDec picks and scores peaks in Python, after its C core has
## run. The core's own C scoring (UD_score.c) finds the same peaks but
## computes the scores in a slightly different way, so unidecr uses this
## port, which matches Python UniDec, the parity reference.
## Picking and scoring are separate steps: peaks from any picking method
## can be scored, and peaks can be picked again with other settings
## without running the deconvolution again.
##
## A mass distribution is a two-column numeric matrix with columns "mass"
## and "intensity", masses in increasing order. Peaks are a data frame
## with columns "mass" and "height".

## UniDec's defaults for the keywords of peak picking and scoring
## (unidec/modules/unidecstructure.py, v.9.0.2). An integration bound of
## NA is not set; the peak window then takes its place.
.UNIDEC_PEAK_DEFAULTS <- list(peakwindow = 500, peakthresh = 0.1,
    normthresh = 1, peaknorm = 1, massbins = 10, adductmass = 1.007276467,
    orbimode = 0, integratelb = NA_real_, integrateub = NA_real_)

## Fill in defaults and check the peak keywords of a UniDec configuration.
.peakConfig <- function(config) {
    if (!is.list(config))
        stop("'config' must be a named list")
    cfg <- .UNIDEC_PEAK_DEFAULTS
    given <- intersect(names(config), names(cfg))
    cfg[given] <- config[given]
    for (k in names(cfg)) {
        v <- .asNumber(cfg[[k]])
        open <- k %in% c("integratelb", "integrateub")
        if (length(v) != 1L || (is.na(v) && !open))
            stop("configuration keyword '", k, "' must be a single number")
        cfg[[k]] <- v
    }
    if (cfg$massbins <= 0)
        stop("'massbins' must be positive")
    cfg
}

.checkMassMatrix <- function(x) {
    if (is.data.frame(x))
        x <- as.matrix(x)
    if (!is.matrix(x) || !is.numeric(x) || ncol(x) != 2L)
        stop("'x' must be a numeric matrix with two columns ",
            "(mass, intensity)")
    colnames(x) <- c("mass", "intensity")
    if (anyNA(x) || !all(is.finite(x)))
        stop("'x' must not contain missing or infinite values")
    if (is.unsorted(x[, "mass"]))
        stop("masses must be in increasing order")
    x
}

#' Pick peaks in a deconvolved mass distribution
#'
#' Internal. `method = "unidec"` (the default) is UniDec's peak
#' detection (peakdetect()): a point is a peak if it is the largest
#' within `window` (in Da) on either side, no earlier point in that
#' window has the same intensity, and it lies above `threshold`:
#' - with `normthresh = 1` and `threshold <= 1`: above `threshold` times
#'   the largest intensity;
#' - with `normthresh = 1` and `threshold > 1`: above `threshold` times
#'   a noise level, the 90 % quantile of the nonzero intensities (UniDec
#'   picks the value at position round(0.9 n) of the sorted values);
#' - with `normthresh = 0`: above `threshold` itself.
#' `binsize` is the spacing of the mass axis (UniDec's massbins); the
#' window in points is `window / binsize`, as in UniDec.
#'
#' `method = "localMaxima"` is the peak picking of
#' `Spectra::pickPeaks()` from RforMassSpectrometry: local maxima within
#' `halfWindowSize` points on either side ([MsCoreUtils::localMaxima()])
#' that lie above `snr` times the noise ([MsCoreUtils::noise()], method
#' `noise`, `"MAD"` or `"SuperSmoother"`). With `k > 0`, the mass of each
#' peak is refined to the intensity-weighted mean of the `k` neighbouring
#' points on either side ([MsCoreUtils::refineCentroids()], with
#' `refineThreshold` and `descending`).
#'
#' @return `data.frame` with columns `mass` and `height`.
#'
#' @noRd
.pickPeaks <- function(x, method = c("unidec", "localMaxima"),
    window = 500, threshold = 0.1, normthresh = 1, binsize = 10,
    halfWindowSize = 2L, noise = c("MAD", "SuperSmoother"), snr = 0,
    k = 0L, refineThreshold = 0, descending = FALSE, ...) {
    method <- match.arg(method)
    x <- .checkMassMatrix(x)
    if (method == "localMaxima") {
        y <- x[, "intensity"]
        n <- MsCoreUtils::noise(x[, "mass"], y, method = match.arg(noise),
            ...)
        p <- which(MsCoreUtils::localMaxima(y, hws = halfWindowSize) &
            y > snr * n)
        mass <- if (k > 0L) MsCoreUtils::refineCentroids(x[, "mass"], y,
            p = p, k = k, threshold = refineThreshold,
            descending = descending) else x[p, "mass"]
        return(data.frame(mass = unname(mass), height = unname(y[p])))
    }
    .peakDetectUniDec(x, window = window / binsize, threshold = threshold,
        norm = normthresh)
}

## Port of peakdetect() with a window in points, for a two-column matrix
## (position, intensity) in increasing order of position; returns a
## data frame (mass, height). Indices below are 1-based; the comments
## give UniDec's 0-based expressions.
.peakDetectUniDec <- function(x, window, threshold, norm) {
    y <- x[, 2L]
    n <- length(y)
    none <- data.frame(mass = numeric(), height = numeric())
    if (!n)
        return(none)
    if (norm == 1 && threshold > 1) {
        ## Noise level: sdat[round(l1 * 90 / 100.)] of the sorted
        ## nonzero intensities (R's round() also rounds half to even).
        s <- sort(y[y > 0])
        if (!length(s))
            return(none)
        noiseLevel <- s[min(round(length(s) * 90 / 100) + 1, length(s))]
        threshold <- noiseLevel * threshold / max(s)
    }
    maxval <- if (norm != 0) max(y) else 1
    keep <- logical(n)
    for (i in which(y > maxval * threshold)) {
        ## start = int(i - window), end = int(i + window) + 1, clipped
        ## to [0, length]; int() truncates towards 0.
        i0 <- i - 1L
        start <- max(0, trunc(i0 - window))
        end <- min(n, trunc(i0 + window) + 1)
        w <- y[(start + 1):end]
        before <- if (start < i0) y[(start + 1):i0] else numeric()
        keep[i] <- y[i] == max(w) && all(y[i] != before)
    }
    data.frame(mass = unname(x[keep, 1L]), height = unname(y[keep]))
}

## Position of the element of sorted `a` nearest to `target`, as
## UniDec's nearest() (bisect_left, ties to the lower index); 1-based.
.nearest <- function(a, target) {
    i <- sum(a < target)
    n <- length(a)
    if (i <= 0L)
        return(1L)
    if (i >= n)
        return(n)
    if (abs(a[i + 1L] - target) > abs(a[i] - target)) i else i + 1L
}

## Normalise peak heights and the mass distribution as setup_peaks():
## peaknorm 1 scales the highest peak to 100, peaknorm 2 the sum of the
## peaks to 100, and any other value scales the peaks so that the
## highest peak keeps its height relative to the largest intensity of
## the mass distribution. Returns both.
.normalizePeaks <- function(peaks, x, peaknorm = 1) {
    norm <- switch(as.character(peaknorm),
        "1" = max(peaks$height) / 100,
        "2" = sum(peaks$height) / 100,
        max(peaks$height) / max(x[, "intensity"]))
    if (norm == 0)
        norm <- 1
    peaks$height <- peaks$height / norm
    x[, "intensity"] <- x[, "intensity"] / norm
    list(peaks = peaks, mass = x)
}

## Full width at half maximum of each peak, as peaks_error_FWHM(): from
## the peak, walk outwards to the first point on either side at or below
## half the peak's height. An interval more than 3:1 asymmetric is
## shortened on its long side and flagged (badFWHM). Adds columns
## errorFWHM, fwhmLow, fwhmHigh and badFWHM.
.peaksFwhm <- function(peaks, x, level = 0.5) {
    m <- x[, "mass"]
    y <- x[, "intensity"]
    n <- length(y)
    div <- max(y) / max(peaks$height)
    lo <- hi <- numeric(nrow(peaks))
    bad <- logical(nrow(peaks))
    for (p in seq_len(nrow(peaks))) {
        idx <- .nearest(m, peaks$mass[p])
        val <- peaks$height[p] * div * level
        ## First point on either side at or below val; the edge of the
        ## data if there is none.
        left <- which(y[seq_len(idx - 1L)] <= val)
        right <- which(y[seq_len(n - idx) + idx] <= val)
        iStart <- if (length(left)) max(left) else 1L
        iEnd <- if (length(right)) idx + min(right) else n
        mlow <- m[iStart]
        mhigh <- m[iEnd]
        diff <- abs(c(mlow, mhigh) - peaks$mass[p])
        width <- mhigh - mlow
        r <- if (width != 0) diff / width else diff * 0
        cutoff <- 0.75
        if (r[1L] > cutoff) {
            mlow <- peaks$mass[p] - diff[2L] * cutoff / (1 - cutoff)
            bad[p] <- TRUE
        } else if (r[2L] > cutoff) {
            mhigh <- peaks$mass[p] + diff[1L] * cutoff / (1 - cutoff)
            bad[p] <- TRUE
        }
        lo[p] <- mlow
        hi[p] <- mhigh
    }
    peaks$errorFWHM <- hi - lo
    peaks$fwhmLow <- lo
    peaks$fwhmHigh <- hi
    peaks$badFWHM <- bad
    peaks
}

## Area of the mass distribution `x` around each of `masses`, as
## integrate(): the trapezoidal area over the points from mass +
## range[1] (included) to mass + range[2] (excluded). As in UniDec, a
## range that holds a single point gives its intensity and an empty one
## 0. Needs only a mass distribution, so it works for any masses.
.massAreas <- function(x, masses, range) {
    m <- x[, "mass"]
    y <- x[, "intensity"]
    first <- findInterval(masses + range[1L], m, left.open = TRUE) + 1L
    last <- findInterval(masses + range[2L], m, left.open = TRUE)
    vapply(seq_along(masses), function(p) {
        n <- last[p] - first[p] + 1L
        if (n < 1L)
            return(0)
        i <- seq.int(first[p], last[p])
        if (n == 1L)
            return(unname(y[i]))
        sum(diff(m[i]) * (y[i[-1L]] + y[i[-n]]) / 2)
    }, numeric(1))
}

## The masses that .massAreas() covers, relative to a peak, from the list
## of .peakConfig(): the peak window on a side that is not set.
.integrationRange <- function(cfg) {
    range <- c(cfg$integratelb, cfg$integrateub)
    unset <- is.na(range)
    range[unset] <- (c(-1, 1) * cfg$peakwindow)[unset]
    range
}

## Scale areas as normalize_peaks(): peaknorm 1 scales the largest area
## to 100, peaknorm 2 their sum to 100; any other value keeps them.
.normalizeAreas <- function(areas, peaknorm = 1) {
    norm <- switch(as.character(peaknorm), "1" = max(areas) / 100,
        "2" = sum(areas) / 100, 1)
    if (norm != 0) areas / norm else areas
}

## Mean and standard deviation of `values`, weighted; NA without weight.
.weightedMeanSd <- function(values, weights) {
    s <- sum(weights)
    if (!length(values) || s == 0)
        return(c(NA_real_, NA_real_))
    avg <- sum(values * weights) / s
    c(avg, sqrt(sum((values - avg)^2 * weights) / s))
}

## Centre of gravity of the mass distribution inside each peak's FWHM
## interval, without its ends (center_of_mass()).
.peakCentroids <- function(peaks, x) {
    vapply(seq_len(nrow(peaks)), function(p) {
        i <- .indexRange(x[, "mass"], c(peaks$fwhmLow[p],
            peaks$fwhmHigh[p]), open = TRUE)
        .weightedMeanSd(x[i, "mass"], x[i, "intensity"])[1L]
    }, numeric(1))
}

## Intensity of each peak (rows) at each charge state (columns): the
## m/z grid, interpolated at the m/z of the peak's mass
## (make_peaks_mztab()); 0 outside the spectrum.
.peakChargeIntensities <- function(masses, mzgrid, mz, charges,
    adductmass) {
    n <- length(mz)
    out <- vapply(seq_along(charges), function(j) {
        at <- (masses + adductmass * charges[j]) / charges[j]
        ok <- at > mz[1L] & at < mz[n]
        i <- findInterval(at[ok], mz, rightmost.closed = TRUE)
        w <- (at[ok] - mz[i]) / (mz[i + 1L] - mz[i])
        v <- numeric(length(masses))
        v[ok] <- mzgrid[i, j] * (1 - w) + mzgrid[i + 1L, j] * w
        v
    }, numeric(length(masses)))
    matrix(out, nrow = length(masses))
}

## Spread of a peak's mass between charge states (peaks_error_mean()):
## each charge state's highest point within two FWHM of the peak, and
## the standard deviation of their masses, weighted by their intensity.
## Charge states below 1 % of the strongest one are left out. As in
## UniDec, the upper end of the window is excluded.
.peakMassSd <- function(peaks, mass, massgrid, window) {
    vapply(seq_len(nrow(peaks)), function(p) {
        w <- if (peaks$errorFWHM[p] > 0) 2 * peaks$errorFWHM[p] else window
        centre <- mass[.nearest(mass, peaks$mass[p])]
        from <- .nearest(mass, centre - w)
        n <- .nearest(mass, centre + w) - from
        if (n < 1L)
            return(NA_real_)
        g <- massgrid[from + seq_len(n) - 1L, , drop = FALSE]
        top <- apply(g, 2L, which.max)
        ints <- g[cbind(top, seq_along(top))]
        keep <- ints > 0.01 * max(ints)
        .weightedMeanSd(mass[from + top[keep] - 1L], ints[keep])[2L]
    }, numeric(1))
}

#' Measure peaks as UniDec's peak export does
#'
#' Internal. Port of the peak values that export_params() writes:
#' - `area`: area of the mass distribution within the integration range
#'   (`integratelb` to `integrateub`, relative to the peak's mass; the
#'   peak window on either side where not set), normalised by `peaknorm`;
#' - `centroid`: centre of gravity within the FWHM interval;
#' - `avgCharge`, `sdCharge`: mean charge state and its standard
#'   deviation, weighted by the peak's intensity at each charge state;
#' - `sdMass`: standard deviation of the mass between charge states.
#' Where a value has no signal to be computed from it is `NA` (UniDec
#' gives 0 or -1).
#'
#' @param peaks `data.frame` from `.peaksFwhm()`.
#' @param mass,massgrid,mzgrid,mz,charges,cfg as for `.scorePeaks()`.
#'
#' @return `peaks` with the columns above added.
#'
#' @noRd
.measurePeaks <- function(peaks, mass, massgrid, mzgrid, mz, charges,
    cfg) {
    peaks$area <- .normalizeAreas(.massAreas(mass, peaks$mass,
        .integrationRange(cfg)), cfg$peaknorm)
    peaks$centroid <- .peakCentroids(peaks, mass)
    ints <- .peakChargeIntensities(peaks$mass, mzgrid, mz, charges,
        cfg$adductmass)
    z <- apply(ints, 1L, function(w) .weightedMeanSd(charges, w))
    peaks$avgCharge <- z[1L, ]
    peaks$sdCharge <- z[2L, ]
    peaks$sdMass <- .peakMassSd(peaks, mass[, "mass"], massgrid,
        cfg$peakwindow)
    peaks
}

## np.average(values, weights) with UniDec's weighted_avg() guard.
.weightedAvg <- function(values, weights) {
    if (sum(weights) == 0)
        return(0)
    sum(values * weights) / sum(weights)
}

## a / b, or 0 if b is 0 (safedivide1()).
.safeDivide <- function(a, b) if (b != 0) a / b else a * 0

## score_minimum(): 1 if the dip `minimum` between a peak and its
## neighbour reaches half the peak's height, falling linearly to 0 as the
## dip rises to the full height.
.scoreMinimum <- function(height, minimum) {
    x1 <- height / 2
    if (minimum > x1) 1 - (minimum - x1) / (height - x1) else 1
}

## Mass window around a peak for the scores: the FWHM interval widened
## xfwhm times on either side; a side of zero width becomes
## massbins * xfwhm.
.scoreWindow <- function(peak, massbins, xfwhm) {
    d <- abs(c(peak$fwhmLow, peak$fwhmHigh) - peak$mass) * xfwhm
    d[d == 0] <- massbins * xfwhm
    c(peak$mass - d[1L], peak$mass + d[2L])
}

#' Score peaks as UniDec's DScore
#'
#' Internal. Port of dscore() with its defaults (xfwhm = 2, power = 2,
#' scores on the fit). For each peak, the DScore is the product of four
#' scores between 0 and 1:
#' - `mscore` (peak shape): how well each charge state's mass
#'   distribution around the peak matches their sum;
#' - `uscore` (uniqueness): how much of the fitted spectrum at the peak's
#'   m/z values, per charge state, this peak explains;
#' - `fscore` (FWHM): penalises peaks that are not separated from their
#'   neighbours by a dip to half height;
#' - `cs_score` (charge states): penalises charge-state distributions
#'   with more than one maximum.
#' The UniScore is the mean DScore, weighted by squared peak height,
#' times the R squared of the fit.
#'
#' @param peaks `data.frame` from `.peaksFwhm()`.
#' @param mass mass distribution matrix (mass, intensity), the one the
#'     peaks were normalised with.
#' @param massgrid,mzgrid intensity per mass (or per data point) and
#'     charge state, from `.runUniDecCore()`.
#' @param mz `numeric`, m/z values of the spectrum the core received.
#' @param fit `numeric`, the core's fit at `mz`.
#' @param charges `integer`, the charge states (columns of the grids).
#' @param cfg list from `.peakConfig()`.
#' @param rsquared `numeric(1)`, R squared of the fit.
#'
#' @return `list` with `peaks` (with columns `dscore`, `mscore`,
#'     `uscore`, `fscore`, `cs_score` added) and `uniscore`.
#'
#' @noRd
.scorePeaks <- function(peaks, mass, massgrid, mzgrid, mz, fit, charges,
    cfg, rsquared, xfwhm = 2, power = 2) {
    np <- nrow(peaks)
    if (!np)
        return(list(peaks = peaks, uniscore = 0))
    if (nrow(massgrid) != nrow(mass) || nrow(mzgrid) != length(mz) ||
        ncol(massgrid) != length(charges) || ncol(mzgrid) != length(charges))
        stop("grids do not match the mass distribution or the spectrum")
    m <- mass[, "mass"]
    sc <- matrix(NA_real_, np, 4L,
        dimnames = list(NULL, c("mscore", "uscore", "fscore", "cs_score")))
    for (p in seq_len(np)) {
        pk <- peaks[p, ]
        win <- .scoreWindow(pk, cfg$massbins, xfwhm)
        ## Mass grid around the peak: rows are masses, columns charges.
        ints <- massgrid[.indexRange(m, win, open = TRUE), , drop = FALSE]
        sc[p, "mscore"] <- .mscore(ints, power)
        sc[p, "cs_score"] <- .csscore(ints)
        sc[p, "uscore"] <- .uscore(win, mz, fit, mzgrid, charges,
            cfg$adductmass, cfg$orbimode, power)
        sc[p, "fscore"] <- .fscore(pk, mass, peaks$mass, cfg$massbins)
    }
    peaks$dscore <- apply(sc, 1L, prod)
    peaks <- cbind(peaks, sc)
    uniscore <- .weightedAvg(peaks$dscore, peaks$height^power) * rsquared
    list(peaks = peaks, uniscore = uniscore)
}

## Indices of the sorted values `x` inside the interval `win`, with or
## without its ends (`open`).
.indexRange <- function(x, win, open = FALSE) {
    first <- findInterval(win[1L], x, left.open = !open) + 1L
    last <- findInterval(win[2L], x, left.open = open)
    seq_len(max(0L, last - first + 1L)) + first - 1L
}

## pks_mscore(): per charge state, 1 - sum |Y - X| / sum X, where Y is
## that charge state's intensities over the masses and X the sum over all
## charge states scaled to the same total; mean weighted by total^power.
.mscore <- function(ints, power) {
    msum <- rowSums(ints)
    msum <- msum / max(msum)
    sY <- colSums(ints)
    rats <- vapply(seq_len(ncol(ints)), function(j) {
        X <- msum * sY[j] / sum(msum)
        1 - .safeDivide(sum(abs(ints[, j] - X)), sum(X))
    }, numeric(1))
    .weightedAvg(rats, sY^power)
}

## pks_csscore(): area of the summed charge-state distribution that rises
## again on the way down from its maximum, relative to its total.
.csscore <- function(ints) {
    sumz <- colSums(ints)
    sumz <- sumz / max(sumz)
    zm <- which.max(sumz)
    bad <- 0
    for (path in list(seq.int(zm, length(sumz)), seq.int(zm, 1L))) {
        low <- sumz[zm]
        for (v in sumz[path[-1L]]) {
            if (v < low) low <- v else bad <- bad + v - low
        }
    }
    1 - .safeDivide(bad, sum(sumz))
}

## pks_uscore() with get_mzstack(fitdat = True): per charge state z, over
## the m/z values of the peak's mass window, 1 - sum |fit - grid| /
## sum fit; mean weighted by sum(grid)^power.
.uscore <- function(win, mz, fit, mzgrid, charges, adductmass, orbimode,
    power) {
    rats <- weights <- numeric(length(charges))
    ## First and last data point of the window at each charge state.
    first <- findInterval((win[1L] + charges * adductmass) / charges, mz,
        left.open = TRUE) + 1L
    last <- findInterval((win[2L] + charges * adductmass) / charges, mz)
    for (j in seq_along(charges)) {
        z <- charges[j]
        sel <- seq_len(max(0L, last[j] - first[j] + 1L)) + first[j] - 1L
        X <- fit[sel]
        Y <- mzgrid[sel, j]
        if (orbimode == 1)
            Y <- Y * z
        rats[j] <- 1 - .safeDivide(sum(abs(X - Y)), sum(X))
        weights[j] <- sum(Y)
    }
    .weightedAvg(rats, weights^power)
}

## pks_fscore(): penalise a flagged (asymmetric) FWHM by the dip on its
## long side, and each other peak inside the FWHM interval by the dip
## between the two peaks (score_minimum()).
.fscore <- function(pk, mass, allMasses, massbins) {
    m <- mass[, "mass"]
    y <- mass[, "intensity"]
    height <- y[.nearest(m, pk$mass)]
    chopMin <- function(a, b) min(y[.indexRange(m, c(a, b))])
    f <- 1
    lo <- pk$fwhmLow
    hi <- pk$fwhmHigh
    if (pk$badFWHM) {
        f <- if (abs(lo - pk$mass) > abs(hi - pk$mass))
            .scoreMinimum(height, chopMin(lo - massbins, pk$mass))
        else .scoreMinimum(height, chopMin(pk$mass, hi + massbins))
    }
    ## Dips to the other peaks: running minima from the peak outwards.
    below <- allMasses[lo < allMasses & allMasses < pk$mass]
    above <- allMasses[pk$mass < allMasses & allMasses < hi]
    dips <- c(
        .runningDip(y, findInterval(pk$mass, m),
            findInterval(below, m, left.open = TRUE) + 1L, -1L, height),
        .runningDip(y, findInterval(pk$mass, m, left.open = TRUE) + 1L,
            findInterval(above, m), 1L, height))
    for (d in dips)
        f <- f * .scoreMinimum(height, d)
    f
}

## Smallest value of y between index `from` and each index in `to`, all
## of them after (`step` 1) or before (`step` -1) `from`. Peaks moved by
## refineCentroids() can have no mass axis point between them; they have
## no dip, so `none`.
.runningDip <- function(y, from, to, step, none) {
    n <- (to - from) * step + 1L
    low <- cummin(y[from + step * (seq_len(max(0L, n)) - 1L)])
    out <- low[pmax(n, 1L)]
    out[n < 1L] <- none
    out
}
