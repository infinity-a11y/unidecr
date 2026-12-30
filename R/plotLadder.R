## Charge-state ladders on the m/z spectrum and stacked series.

#' Plot charge-state ladders
#'
#' @description
#' A molecule of one mass appears in the m/z spectrum as a ladder of
#' peaks, one per charge state. `plotChargeLadder()` draws the
#' preprocessed spectrum of a [UniDecResult] and marks on it the ladder
#' of each picked mass peak, with one colour and symbol per species and
#' the charge of each peak.
#'
#' The ladder of a mass *M* has a peak at (*M* + *z* * `adductMass`) / *z*
#' for each charge *z*. Shown are the charges to which UniDec assigned at
#' least `threshold` times the intensity of the species' strongest
#' charge, as in UniDec's own plot of its peaks.
#'
#' With `style = "comb"` each species has its own row above the
#' spectrum, with one tick per charge, which stays readable when the
#' ladders of many species overlap. With `style = "spectrum"` symbols
#' sit on the spectrum itself, as in UniDec.
#'
#' Charge labels that would cover another label are left out; labels of
#' stronger peaks are kept first. A larger plot shows more of them.
#' The m/z axis shows all ladders and the signal above 5% of the
#' maximum; use
#' `ggplot2::coord_cartesian()` on the returned plot to zoom in.
#'
#' @param object a [UniDecResult], made with `keepGrids = TRUE`.
#'
#' @param i `integer(1)`, the spectrum to plot. Default 1.
#'
#' @param peaks `NULL` or `integer`, the mass peaks whose ladders are
#'     drawn, as positions in the spectrum's peak table (the rows of
#'     `massPeaks(object[i])`). `NULL` (default) takes the highest peaks,
#'     at most six, and says so if the spectrum has more.
#'
#' @param labels `NULL` or `character`, names of the species, one for
#'     each row of `massPeaks(object[i])`. `NA` and `NULL` (default)
#'     stand for the mass.
#'
#' @param threshold `numeric(1)` from 0 to 1, the lowest intensity of a
#'     charge state to show, relative to the strongest charge state of
#'     its species. Default 0.1.
#'
#' @param style `character(1)`, `"comb"` (default) or `"spectrum"`; see
#'     above.
#'
#' @return A `ggplot` object.
#'
#' @seealso [plotUniDec()], [plotStacked()], [massPeaks()]
#'
#' @examples
#' ## A simulated mixture of a 20 kDa protein with and without a ligand
#' ## of 800 Da.
#' mz <- seq(900, 2200, by = 0.5)
#' ladder <- function(mass) rowSums(sapply(10:20, function(z)
#'     exp(-(mz - mass / z - 1.007276467)^2 / (2 * 1.5^2))))
#' x <- cbind(mz = mz, intensity = ladder(20000) + 0.6 * ladder(20800))
#' ## The threshold leaves out a small peak at half the mass, which
#' ## fits the even charge states.
#' res <- deconvoluteUniDec(x, UniDecParam(chargeRange = c(5, 30),
#'     massRange = c(10000, 30000), peakThreshold = 0.2))
#'
#' massPeaks(res)$mass
#' plotChargeLadder(res, labels = c("Protein", "Protein + ligand"))
#' plotChargeLadder(res, style = "spectrum")
#'
#' @importFrom ggplot2 scale_shape_manual scale_y_continuous geom_segment
#'     expansion guides
#'
#' @export
plotChargeLadder <- function(object, i = 1L, peaks = NULL, labels = NULL,
    threshold = 0.1, style = c("comb", "spectrum")) {
    r <- .resultOf(object, i)
    style <- match.arg(style)
    if (!is.numeric(threshold) || length(threshold) != 1L ||
        is.na(threshold) || threshold < 0 || threshold > 1)
        stop("'threshold' must be a number from 0 to 1")
    pk <- .ladderPeaks(r, peaks, labels)
    ld <- .ladderData(r, i, pk, object@param@adductMass, threshold)
    d <- data.frame(x = r$processed[, "mz"],
        intensity = r$processed[, "intensity"])
    lim <- .signalRange(d, ld$x)
    d <- d[d$x >= lim[1L] & d$x <= lim[2L], , drop = FALSE]
    p <- ggplot(d, aes(x = .data$x, y = .data$intensity)) +
        geom_line(colour = "grey40", linewidth = 0.3) +
        labs(x = "m/z", y = "Intensity") +
        theme_bw()
    if (!nrow(ld))
        return(p + scale_x_continuous(labels = .formatNumber))
    if (style == "comb") .addComb(p, ld, max(d$intensity))
        else .addMarkers(p, ld)
}

## The peaks of one stored result to draw (row, mass, height, label).
.ladderPeaks <- function(r, peaks = NULL, labels = NULL, most = 6L) {
    pk <- .peakTable(r$peaks)[, c("mass", "height")]
    n <- nrow(pk)
    if (!is.null(labels) && (!is.character(labels) || length(labels) != n))
        stop("'labels' must be a character vector with one label for ",
            "each of the ", n, " peaks of the spectrum")
    pk$label <- sprintf("%s Da", .formatNumber(round(pk$mass)))
    if (!is.null(labels))
        pk$label[!is.na(labels)] <- labels[!is.na(labels)]
    if (is.null(peaks)) {
        peaks <- order(pk$height, decreasing = TRUE)
        if (n > most) {
            peaks <- peaks[seq_len(most)]
            message("showing the ", most, " highest of ", n, " peaks; ",
                "choose others with 'peaks'")
        }
        peaks <- sort(peaks)
    } else if (!is.numeric(peaks) || anyNA(peaks) ||
        !all(peaks %in% seq_len(n)) || anyDuplicated(peaks))
        stop("'peaks' must be different positions between 1 and ", n)
    pk[peaks, , drop = FALSE]
}

## One row per charge state of each peak in `pk` that is at least
## `threshold` times as intense as the strongest charge state of that
## peak: its place on the spectrum (x, intensity), charge label and
## species. As make_peaks_mztab() and makeplot4() of Python UniDec.
.ladderData <- function(r, i, pk, adductMass, threshold) {
    g <- .unpackGrid(r$mzgrid)
    if (!length(g))
        stop("spectrum ", i, ": the charge state grids were not kept ",
            "(keepGrids = FALSE)")
    mz <- r$processed[, "mz"]
    z <- r$charges
    sign <- if (adductMass < 0) "-" else "+"
    ints <- .peakChargeIntensities(pk$mass, g, mz, z, adductMass)
    out <- lapply(seq_len(nrow(pk)), function(k) {
        keep <- ints[k, ] > 0 & ints[k, ] >= threshold * max(ints[k, ])
        charge <- z[keep]
        x <- (pk$mass[k] + charge * adductMass) / charge
        data.frame(x = x, charge = charge,
            intensity = r$processed[.nearest(mz, x), "intensity"],
            chargeLabel = paste0(charge, rep(sign, length(x))),
            species = rep(k, length(x)))
    })
    out <- do.call(rbind, c(out, list(data.frame(x = numeric(),
        charge = numeric(), intensity = numeric(),
        chargeLabel = character(), species = integer()))))
    out$species <- factor(out$species, seq_len(nrow(pk)))
    levels(out$species) <- make.unique(pk$label, sep = " #")
    ## Stronger peaks first, so that they keep their labels.
    out[order(out$intensity, decreasing = TRUE), , drop = FALSE]
}

## Lower and upper end of the axis range to show: intensity above `level`
## times the maximum and all positions `at`, with a margin of 5%.
.signalRange <- function(d, at = numeric(), level = 0.05) {
    on <- d$x[d$intensity > level * max(d$intensity, 0)]
    lim <- range(on, at, if (!length(c(on, at))) d$x)
    lim + c(-0.05, 0.05) * diff(lim)
}

## Symbols and charge labels on the spectrum.
.addMarkers <- function(p, ld) {
    n <- nlevels(ld$species)
    p + geom_point(data = ld, aes(colour = .data$species,
            shape = .data$species), size = 2) +
        geom_text(data = ld, aes(label = .data$chargeLabel,
            colour = .data$species), vjust = -0.8, size = 3,
            check_overlap = TRUE, show.legend = FALSE) +
        scale_colour_manual(values = .speciesColours(n), name = NULL,
            drop = FALSE) +
        scale_shape_manual(values = rep_len(c(16, 17, 15, 18, 4, 1, 2, 0),
            n), name = NULL, drop = FALSE) +
        scale_x_continuous(labels = .formatNumber) +
        scale_y_continuous(expand = expansion(mult = c(0.03, 0.1)))
}

## One row per species above the spectrum, a tick per charge.
.addComb <- function(p, ld, top) {
    n <- nlevels(ld$species)
    step <- 0.15 * top
    ld$y <- top * 1.05 + (n - as.integer(ld$species) + 0.3) * step
    row <- do.call(rbind, lapply(split(ld, ld$species, drop = TRUE),
        function(s) data.frame(from = min(s$x), to = max(s$x),
            y = s$y[1L], species = s$species[1L])))
    breaks <- pretty(c(0, top))
    p + geom_segment(data = ld, aes(xend = .data$x, yend = .data$y,
            colour = .data$species), linewidth = 0.25, alpha = 0.35) +
        geom_segment(data = row, aes(x = .data$from, xend = .data$to,
            y = .data$y, yend = .data$y, colour = .data$species),
            linewidth = 0.4) +
        geom_segment(data = ld, aes(xend = .data$x, y = .data$y,
            yend = .data$y - 0.3 * step, colour = .data$species),
            linewidth = 0.4) +
        geom_text(data = ld, aes(y = .data$y, label = .data$chargeLabel,
            colour = .data$species), vjust = -0.4, size = 2.8,
            check_overlap = TRUE, show.legend = FALSE) +
        geom_text(data = row, aes(x = .data$to, y = .data$y,
            label = paste0("   ", .data$species),
            colour = .data$species), hjust = 0, size = 3,
            show.legend = FALSE) +
        scale_colour_manual(values = .speciesColours(n), drop = FALSE) +
        guides(colour = "none") +
        scale_x_continuous(labels = .formatNumber,
            expand = expansion(mult = c(0.02, 0.2))) +
        scale_y_continuous(breaks = breaks[breaks <= top],
            expand = expansion(mult = c(0.03, 0.08)))
}

## Colours that stay distinct with colour vision deficiency (Okabe-Ito
## without yellow), recycled beyond seven.
.speciesColours <- function(n) {
    rep_len(c("#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00",
        "#56B4E9", "#000000"), n)
}

#' Plot a series of spectra stacked
#'
#' @description
#' Draws the spectra of a [UniDecResult] above each other on one axis,
#' for example a titration or a set of conditions, so that shifts and
#' new peaks can be compared by eye. The first spectrum is at the top.
#' The axis shows the range where any spectrum is above 10% of its
#' maximum; spectra without signal do not widen it. A spectrum whose
#' deconvolution failed keeps its place, without a line. Use
#' `ggplot2::coord_cartesian()` on the returned plot to zoom in.
#'
#' @param object a [UniDecResult].
#'
#' @param type `character(1)`, `"mass"` (default) for the mass
#'     distributions, `"mz"` for the preprocessed spectra.
#'
#' @param labels `NULL` or `character`, names of the spectra: either the
#'     name of one spectra variable of the input (for example
#'     `"sample"`), or one label per spectrum. `NULL` (default) numbers
#'     the spectra.
#'
#' @param normalize `logical(1)`, scale each spectrum to its own maximum
#'     (default `TRUE`). `FALSE` keeps the relative intensities between
#'     spectra; this has a meaning only for results made with
#'     `normalizeData = FALSE`.
#'
#' @return A `ggplot` object.
#'
#' @seealso [plotMassPeaks()] for the picked peaks of a series,
#'     [plotUniDec()], [plotChargeLadder()]
#'
#' @examples
#' ## A simulated titration of a 20 kDa protein with an 800 Da ligand.
#' mz <- seq(900, 2200, by = 0.5)
#' ladder <- function(mass) rowSums(sapply(10:20, function(z)
#'     exp(-(mz - mass / z - 1.007276467)^2 / (2 * 1.5^2))))
#' bound <- c(0, 0.3, 0.7)
#' sps <- S4Vectors::DataFrame(msLevel = 1L,
#'     ligand = c("0 uM", "5 uM", "20 uM"))
#' sps$mz <- rep(list(mz), 3)
#' sps$intensity <- lapply(bound, function(b)
#'     (1 - b) * ladder(20000) + b * ladder(20800))
#' res <- deconvoluteUniDec(Spectra::Spectra(sps),
#'     UniDecParam(chargeRange = c(5, 30), massRange = c(10000, 30000)))
#'
#' plotStacked(res, labels = "ligand")
#' plotStacked(res, type = "mz", labels = "ligand")
#'
#' @export
plotStacked <- function(object, type = c("mass", "mz"), labels = NULL,
    normalize = TRUE) {
    if (!is(object, "UniDecResult"))
        stop("'object' must be a UniDecResult")
    type <- match.arg(type)
    .checkFlag(normalize, "normalize")
    labels <- .stackLabels(object, labels)
    d <- .stackData(object, type, normalize)
    ggplot(d, aes(x = .data$x, y = .data$y, group = .data$spectrum)) +
        geom_line(colour = if (type == "mass") "#0072B2" else "grey20",
            linewidth = 0.4) +
        ## Room for every label, also of a spectrum without a line.
        ggplot2::expand_limits(y = c(0, max(length(labels), 1) - 1)) +
        scale_x_continuous(labels = .formatNumber) +
        scale_y_continuous(breaks = rev(seq_along(labels)) - 1,
            labels = labels, minor_breaks = NULL) +
        labs(x = if (type == "mass") "Mass (Da)" else "m/z", y = NULL) +
        theme_bw()
}

## One label per spectrum, from a spectra variable or given directly.
.stackLabels <- function(object, labels) {
    n <- length(object)
    if (is.null(labels))
        return(as.character(seq_len(n)))
    if (is.character(labels) && length(labels) == 1L &&
        labels %in% spectraVariables(object@spectra))
        return(as.character(spectraData(object@spectra,
            columns = labels)[[1L]]))
    if (length(labels) != n || !is.atomic(labels))
        stop("'labels' must be the name of a spectra variable or one ",
            "label per spectrum")
    as.character(labels)
}

## The spectra in long form (x, y, spectrum). Their baselines are one
## unit apart, the first at the top; the highest peak is 0.9 high.
.stackData <- function(object, type, normalize) {
    n <- length(object)
    if (all(.failed(object)))
        return(data.frame(x = numeric(), y = numeric(),
            spectrum = integer()))
    d <- lapply(object@results, function(r) {
        m <- if (type == "mass") r$mass else r$processed
        data.frame(x = m[, 1L], intensity = m[, 2L])
    })
    top <- vapply(d, function(s) max(s$intensity, 0), numeric(1))
    ## One range for all spectra, so that every line spans the axis; from
    ## spectra with signal, as a blank would show its whole range.
    on <- d[if (any(top > 0)) top > 0 else !.failed(object)]
    lim <- range(vapply(on, .signalRange, numeric(2), level = 0.1))
    if (!normalize)
        top[] <- max(top)
    top[top <= 0] <- 1
    do.call(rbind, lapply(seq_len(n), function(k) {
        s <- d[[k]][d[[k]]$x >= lim[1L] & d[[k]]$x <= lim[2L], ]
        data.frame(x = s$x, y = n - k + 0.9 * s$intensity / top[k],
            spectrum = rep(k, nrow(s)))
    }))
}
