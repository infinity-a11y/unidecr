## ggplot2 plots of a UniDecResult.

#' Plot UniDec results
#'
#' @description
#' Plots of a [UniDecResult], as `ggplot` objects that can be restyled
#' and combined with the usual ggplot2 functions.
#'
#' - `plotUniDec()`: an overview of one spectrum in panels, one below
#'   the other. `panels` chooses them and their order: `"raw"`, the
#'   input spectrum before UniDec's preprocessing; `"fit"`, the
#'   preprocessed spectrum with UniDec's fit; `"mass"`, the mass
#'   distribution; `"charges"`, the charge states (intensity by mass and
#'   charge). The default shows `"fit"`, `"mass"` and `"charges"`, and
#'   leaves out `"charges"` with a message for results made with
#'   `keepGrids = FALSE`.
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
#' @param panels for `plotUniDec()`: `character`, the panels to show,
#'     in this order: any of `"raw"`, `"fit"`, `"mass"` and `"charges"`.
#'     Default `c("fit", "mass", "charges")`.
#'
#' @param peaks `logical(1)`, mark and label the picked peaks. Default
#'     `TRUE`.
#'
#' @return A `ggplot` object.
#'
#' @seealso [deconvoluteUniDec()], [UniDecResult]
#'
#' @examples
#' mz <- seq(900, 2200, by = 0.5)
#' centres <- (20000 + 10:20 * 1.007276467) / 10:20
#' intensity <- rowSums(sapply(centres, function(m)
#'     exp(-(mz - m)^2 / (2 * 1.5^2))))
#' res <- deconvoluteUniDec(cbind(mz = mz, intensity = intensity),
#'     UniDecParam(chargeRange = c(5, 30), massRange = c(10000, 30000)))
#'
#' plotUniDec(res)
#' plotUniDec(res, panels = c("raw", "fit", "mass"))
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
plotUniDec <- function(object, i = 1L,
    panels = c("fit", "mass", "charges")) {
    r <- .resultOf(object, i)
    if (!is.character(panels) || !length(panels) || anyNA(panels) ||
        !all(panels %in% names(.PANELS)) || anyDuplicated(panels))
        stop("'panels' must be one or more of ",
            paste0("\"", names(.PANELS), "\"", collapse = ", "),
            ", each at most once")
    if (missing(panels) && !length(r$massgrid)) {
        message("the charge state grids were not kept (keepGrids = ",
            "FALSE); the charge state panel is left out")
        panels <- setdiff(panels, "charges")
    }
    lev <- unname(.PANELS[panels])
    lines <- list()
    if ("raw" %in% panels) {
        pk <- peaksData(object@spectra[i], columns = c("mz",
            "intensity"))[[1L]]
        lines$raw <- data.frame(x = pk[, "mz"],
            intensity = pk[, "intensity"], series = "Input")
    }
    if ("fit" %in% panels)
        lines$fit <- .fitData(r)
    if ("mass" %in% panels)
        lines$mass <- cbind(.massData(r), series = "Mass")
    for (nm in names(lines))
        lines[[nm]]$panel <- factor(.PANELS[[nm]], lev)
    p <- ggplot()
    if ("charges" %in% panels) {
        cs <- .chargeData(r, i)
        cs$panel <- factor(.PANELS[["charges"]], lev)
        p <- p + geom_raster(data = cs, aes(x = .data$mass,
            y = .data$charge, fill = .data$intensity)) +
            scale_fill_viridis_c(name = "Intensity")
    }
    if (length(lines))
        p <- p + geom_line(data = do.call(rbind, unname(lines)),
            aes(x = .data$x, y = .data$intensity, colour = .data$series)) +
            scale_colour_manual(values = c(Input = "grey50",
                Data = "grey20", Fit = "#D55E00", Mass = "#0072B2"),
                name = NULL)
    p + facet_wrap(~ panel, ncol = 1L, scales = "free") +
        scale_x_continuous(labels = .formatNumber) +
        labs(x = NULL, y = NULL) +
        theme_bw()
}

## Panels of plotUniDec(): name = argument value, value = panel title.
.PANELS <- c(raw = "Input spectrum (m/z)",
    fit = "Spectrum and fit (m/z)",
    mass = "Mass distribution (Da)",
    charges = "Charge states (charge by mass, Da)")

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
    pk$spectrum <- factor(pk$spectrumIndex, levels = seq_along(object))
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
    r <- object@results[[i]]
    if (.isFailed(r))
        stop("the deconvolution of this spectrum failed (", r$failure, ")")
    r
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
    format(x, big.mark = ",", decimal.mark = ".", scientific = FALSE,
        trim = TRUE)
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
