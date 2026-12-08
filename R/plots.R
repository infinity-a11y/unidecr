## ggplot2 plots of a UniDecResult (D-023, point 12).

#' Plot UniDec results
#'
#' @description
#' Plots of a [UniDecResult], as `ggplot` objects that can be restyled
#' and combined with the usual ggplot2 functions.
#'
#' - `plotUniDec()`: an overview of one spectrum, in three panels: the
#'   preprocessed spectrum with UniDec's fit, the mass distribution with
#'   the picked peaks, and the charge states (intensity by mass and
#'   charge).
#' - `plotFit()`: the preprocessed spectrum (m/z) and the fit.
#' - `plotMassSpectrum()`: the mass distribution, with the picked peaks
#'   marked and labelled with their masses.
#' - `plotChargeStates()`: intensity by mass and charge state, from the
#'   mass-by-charge grid.
#' - `plotMassPeaks()`: the peaks of all spectra, one row per spectrum,
#'   point size by height and colour by DScore.
#'
#' Mass axes show the range where the mass distribution is above 0.5% of
#' its maximum, with a margin; use `ggplot2::coord_cartesian()` on the
#' returned plot to show another range. The charge state panels need the
#' grids, so they fail on results made with `keepGrids = FALSE`.
#'
#' @param object a [UniDecResult].
#'
#' @param i `integer(1)`, the spectrum to plot. Default 1.
#'
#' @param peaks `logical(1)`, mark and label the picked peaks. Default
#'     `TRUE`.
#'
#' @return A `ggplot` object.
#'
#' @seealso [deconvolute()], [UniDecResult]
#'
#' @examples
#' mz <- seq(900, 2200, by = 0.5)
#' centres <- (20000 + 10:20 * 1.007276467) / 10:20
#' intensity <- rowSums(sapply(centres, function(m)
#'     exp(-(mz - m)^2 / (2 * 1.5^2))))
#' res <- deconvolute(cbind(mz = mz, intensity = intensity),
#'     UniDecParam(chargeRange = c(5, 30), massRange = c(10000, 30000)))
#'
#' plotUniDec(res)
#' plotMassSpectrum(res)
#' plotFit(res)
#' plotChargeStates(res)
#' plotMassPeaks(res)
#'
#' @name plotUniDec
NULL

#' @rdname plotUniDec
#'
#' @importFrom ggplot2 ggplot aes geom_line geom_point geom_text
#'     geom_raster facet_wrap labs theme_bw scale_colour_manual
#'     scale_fill_viridis_c scale_colour_viridis_c scale_x_continuous .data
#'
#' @export
plotUniDec <- function(object, i = 1L) {
    r <- .resultOf(object, i)
    fit <- .fitData(r)
    fit$panel <- "Spectrum and fit (m/z)"
    mass <- .massData(r)
    mass$panel <- "Mass distribution (Da)"
    cs <- .chargeData(r, i)
    cs$panel <- "Charge states (charge by mass, Da)"
    lev <- c(fit$panel[1L], mass$panel[1L], cs$panel[1L])
    fit$panel <- factor(fit$panel, lev)
    mass$panel <- factor(mass$panel, lev)
    mass$series <- "Mass"
    cs$panel <- factor(cs$panel, lev)
    ggplot() +
        geom_raster(data = cs, aes(x = .data$mass, y = .data$charge,
            fill = .data$intensity)) +
        geom_line(data = fit, aes(x = .data$x, y = .data$intensity,
            colour = .data$series)) +
        geom_line(data = mass, aes(x = .data$x, y = .data$intensity,
            colour = .data$series)) +
        facet_wrap(~ panel, ncol = 1L, scales = "free") +
        scale_colour_manual(values = c(Data = "grey20", Fit = "#D55E00",
            Mass = "#0072B2"), name = NULL) +
        scale_fill_viridis_c(name = "Intensity") +
        scale_x_continuous(labels = .formatNumber) +
        labs(x = NULL, y = NULL) +
        theme_bw()
}

#' @rdname plotUniDec
#'
#' @export
plotFit <- function(object, i = 1L) {
    d <- .fitData(.resultOf(object, i))
    ggplot(d, aes(x = .data$x, y = .data$intensity,
            colour = .data$series)) +
        geom_line() +
        scale_colour_manual(values = c(Data = "grey20", Fit = "#D55E00"),
            name = NULL) +
        labs(x = "m/z", y = "Intensity") +
        theme_bw()
}

#' @rdname plotUniDec
#'
#' @export
plotMassSpectrum <- function(object, i = 1L, peaks = TRUE) {
    r <- .resultOf(object, i)
    p <- ggplot(.massData(r), aes(x = .data$x, y = .data$intensity)) +
        geom_line(colour = "#0072B2") +
        scale_x_continuous(labels = .formatNumber) +
        labs(x = "Mass (Da)", y = "Intensity") +
        theme_bw()
    pk <- .peakPositions(r)
    if (peaks && nrow(pk))
        p <- p + geom_point(data = pk, colour = "#D55E00") +
            geom_text(data = pk, aes(label = .data$label), vjust = -0.6,
                size = 3)
    p
}

#' @rdname plotUniDec
#'
#' @export
plotChargeStates <- function(object, i = 1L) {
    cs <- .chargeData(.resultOf(object, i), i)
    ggplot(cs, aes(x = .data$mass, y = .data$charge,
            fill = .data$intensity)) +
        geom_raster() +
        scale_fill_viridis_c(name = "Intensity") +
        scale_x_continuous(labels = .formatNumber) +
        labs(x = "Mass (Da)", y = "Charge") +
        theme_bw()
}

#' @rdname plotUniDec
#'
#' @export
plotMassPeaks <- function(object) {
    if (!is(object, "UniDecResult"))
        stop("'object' must be a UniDecResult")
    pk <- as.data.frame(massPeaks(object))
    pk$spectrum <- factor(pk$spectrumIndex, levels = seq_len(length(object)))
    ggplot(pk, aes(x = .data$mass, y = .data$spectrum, size = .data$height,
            colour = .data$dScore)) +
        geom_point() +
        scale_colour_viridis_c(name = "DScore", limits = c(0, 1)) +
        scale_x_continuous(labels = .formatNumber) +
        labs(x = "Mass (Da)", y = "Spectrum", size = "Height") +
        theme_bw()
}

## The stored result of spectrum `i`.
.resultOf <- function(object, i) {
    if (!is(object, "UniDecResult"))
        stop("'object' must be a UniDecResult")
    if (length(i) != 1L || is.na(i) || i < 1L || i > length(object))
        stop("'i' must be one spectrum index between 1 and ",
            length(object))
    object@results[[i]]
}

## Preprocessed spectrum and fit in long form (x, intensity, series).
.fitData <- function(r) {
    mz <- r$processed[, "mz"]
    data.frame(x = c(mz, mz),
        intensity = c(r$processed[, "intensity"], r$fit),
        series = rep(c("Data", "Fit"), each = length(mz)))
}

## Mass distribution (x, intensity) within .massWindow().
.massData <- function(r) {
    keep <- .massWindow(r)
    data.frame(x = r$mass[keep, "mass"],
        intensity = r$mass[keep, "intensity"])
}

## Rows of the mass distribution to show: from the first to the last
## mass above `level` times the maximum, widened by 10% of that span
## on each side (at least 5 points).
.massWindow <- function(r, level = 0.005) {
    y <- r$mass[, "intensity"]
    n <- length(y)
    if (!n || max(y) <= 0)
        return(seq_len(n))
    on <- which(y > level * max(y))
    pad <- max(5L, ceiling(0.1 * (max(on) - min(on))))
    seq.int(max(1L, min(on) - pad), min(n, max(on) + pad))
}

## Axis labels with thousands separators.
.formatNumber <- function(x) {
    format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
}

## Peaks placed on the mass distribution: their heights in the result
## are normalised, so take the distribution's intensity at each mass.
.peakPositions <- function(r) {
    m <- .peakTable(r$peaks)$mass
    if (!length(m))
        return(data.frame(x = numeric(), intensity = numeric(),
            label = character()))
    y <- stats::approx(r$mass[, "mass"], r$mass[, "intensity"],
        xout = m, rule = 2)$y
    data.frame(x = m, intensity = y, label = .formatNumber(round(m)))
}

## Mass-by-charge grid in long form (mass, charge, intensity).
.chargeData <- function(r, i) {
    g <- .unpackGrid(r$massgrid)
    if (!length(g))
        stop("spectrum ", i, ": the charge state grids were not kept ",
            "(keepGrids = FALSE)")
    keep <- .massWindow(r)
    g <- g[keep, , drop = FALSE]
    data.frame(mass = rep(r$mass[keep, "mass"], times = ncol(g)),
        charge = rep(r$charges, each = nrow(g)),
        intensity = as.vector(g))
}
