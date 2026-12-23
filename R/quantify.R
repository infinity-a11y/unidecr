## Code copied from: UniDec v.9.0.2 (Python and C, ported to R; license
## in inst/COPYRIGHTS). Assisted-by: Claude
##
## Peaks across samples, as UniDec's MetaUniDec: the mass distributions
## of all samples are summed, peaks are picked once on the sum, and each
## peak is then read in every sample. A port of make_grid(), get_peaks(),
## peak_extracts() (unidec/src/UD_analysis.c) and of pick_peaks() and
## peaks_error_replicates() (unidec/metaunidec/mudeng.py) to R. Peaks are
## picked by .pickPeaks(), as for a single spectrum.

#' Quantify species across samples
#'
#' @description
#' `quantify()` compares the spectra of a [UniDecResult], usually one per
#' sample. It gives one table with a row per species and a column per
#' sample, as UniDec's batch mode (MetaUniDec) does:
#' 1. the mass distributions of all samples are summed;
#' 2. peaks are picked once, on the sum;
#' 3. the height of each peak is read in every sample.
#'
#' It also measures the area of each peak in every sample, as
#' [massPeaks()] does.
#'
#' So every sample is read at the same masses, also where its own peak
#' picking finds nothing. Give `masses` to read the samples at masses of
#' your own instead.
#'
#' `quantify()` needs only the mass distributions, so it also works on
#' results made with `keepGrids = FALSE`.
#'
#' @section Heights and areas:
#'
#' `method` sets how the height is read:
#'
#' - `method = "height"` (UniDec's default): the intensity at the mass
#'   bin nearest to the peak.
#' - `method = "localMax"`: the largest intensity within `window` (Da) on
#'   either side of the peak. Both ends are rounded to the nearest mass
#'   bin, so choose a multiple of `massBinSize`. Use it if a species
#'   shifts a little between samples, and with `masses` calculated from a
#'   sequence, which rarely fall on the top of a peak. A window that
#'   reaches a neighbouring peak can return the height of that peak.
#'
#' The area is the one of [massPeaks()]: it covers `integrationRange` of
#' [UniDecParam], by default `peakWindow` on either side of the peak, and
#' does not depend on `method`. It is not UniDec's "Area" extraction,
#' which has a window and a threshold of its own. Areas compare species
#' of different peak width better than heights do, but include
#' every neighbour within the range: for species closer than that, set
#' `integrationRange` in `param`.
#'
#' A species that is missing in a sample gets the intensity found there,
#' which is usually 0 or close to it, not `NA`. UniDec cuts each mass
#' distribution to the masses it found; beyond its ends the height is 0.
#'
#' @section Normalisation:
#'
#' Heights and areas are normalised separately.
#'
#' - `normalize = "sampleMax"` (UniDec's default): the largest value of
#'   each sample is 1. The main species then reads 1 in every sample
#'   where it is the largest, so its own changes do not show.
#' - `normalize = "sampleSum"`: the values of each sample add up to 1:
#'   the share of each species, for example in a titration or a time
#'   course. It depends on which species are in the table.
#' - `normalize = "peakMax"`: the largest value of each species is 1.
#' - `normalize = "peakSum"`: the values of each species add up to 1.
#' - `normalize = "none"`: the heights and areas of the mass
#'   distributions.
#'   With the default `normalizeData = TRUE` each spectrum was scaled to
#'   a maximum of 1 before the deconvolution, so these are not absolute
#'   amounts either.
#'
#' @section Which species are found:
#'
#' Peaks are picked on the sum with the peak settings of `param`. A
#' species that occurs in few samples is small in the sum and can fall
#' below `peakThreshold`; lower the threshold or give its mass in
#' `masses`. The charge state grids are not needed, so `param` can change
#' the peak settings on every result.
#'
#' @param object a [UniDecResult].
#'
#' @param masses `NULL` (default) to pick the peaks on the summed mass
#'     distribution, or a `numeric` with the masses (Da) to read. Names
#'     become the row names of the result. A mass outside `massRange` is
#'     an error.
#'
#' @param method `character(1)`, how to read a peak in a sample:
#'     `"height"` (default) or `"localMax"`.
#'
#' @param normalize `character(1)`: `"sampleMax"` (default),
#'     `"sampleSum"`, `"peakMax"`, `"peakSum"` or `"none"`.
#'
#' @param window `numeric(1)`, for `method = "localMax"`: the masses (Da)
#'     to search on either side of a peak. Default 10, as in UniDec.
#'
#' @param param a [UniDecParam] whose peak settings are used to pick the peaks
#'     and to set the range of the areas; defaults to `param(object)`. All
#'     other settings must equal those of `param(object)`.
#'
#' @param ... ignored.
#'
#' @return A [SummarizedExperiment::SummarizedExperiment] with one row
#' per species, by increasing mass, or in the order of `masses`, and one
#' column per spectrum:
#'
#' - assays `height` and `area`: the heights and areas.
#' - `rowData`: the `mass`. For picked peaks also, measured on the sum, the
#'   `height` and `area` (scaled by `peakNorm`), the full width at half maximum
#'   (`fwhm`, `fwhmLow`, `fwhmHigh`, `badFwhm`, see [UniDecResult]), and
#'   `sdMassSamples`: how far the samples disagree about the mass (Da). It is
#'   the standard deviation of the mass at which each sample is largest within
#'   `peakWindow` of the peak, weighted by its intensity there (UniDec's
#'   replicate error). A larger neighbour within `peakWindow` inflates it.
#' - `colData`: the spectra variables of the input.
#' - `metadata`: `method`, `normalize`, `window` and `massSum`, the summed
#'   mass distribution, scaled to a maximum of 1 (or, with
#'   `normalizeData = FALSE`, to the largest intensity of any sample).
#'
#' @seealso [massPeaks()] for the peaks picked in each spectrum on its
#'     own, with their scores.
#'
#' @examples
#' ## Three samples: a 20 kDa protein binds a 500 Da ligand.
#' mz <- seq(900, 2200, by = 0.5)
#' series <- function(mass) rowSums(sapply(10:20, function(z)
#'     exp(-(mz - (mass + z * 1.007276467) / z)^2 / (2 * 1.5^2))))
#' bound <- c(0, 0.3, 0.6)
#' sps <- S4Vectors::DataFrame(msLevel = rep(1L, 3), ligand = c(0, 5, 20))
#' sps$mz <- rep(list(mz), 3)
#' sps$intensity <- lapply(bound, function(b)
#'     (1 - b) * series(20000) + b * series(20500))
#' res <- deconvolute(Spectra::Spectra(sps), UniDecParam(
#'     chargeRange = c(5, 30), massRange = c(15000, 25000),
#'     peakWindow = 200), keepGrids = FALSE)
#'
#' se <- quantify(res, normalize = "sampleSum")
#' SummarizedExperiment::assay(se, "height")
#' SummarizedExperiment::assay(se, "area")
#' SummarizedExperiment::rowData(se)
#' se$ligand
#'
#' ## The same at known masses.
#' se <- quantify(res, masses = c(free = 20000, bound = 20500),
#'     method = "localMax", normalize = "sampleSum")
#' SummarizedExperiment::assay(se, "height")
#'
#' @name quantify
#' @aliases quantify
NULL

#' @rdname quantify
#'
#' @importMethodsFrom ProtGenerics quantify
#'
#' @importFrom SummarizedExperiment SummarizedExperiment
#'
#' @exportMethod quantify
setMethod("quantify", "UniDecResult", function(object, masses = NULL,
    method = c("height", "localMax"), normalize = c("sampleMax",
    "sampleSum", "peakMax", "peakSum", "none"), window = 10,
    param = object@param, ...) {
    method <- match.arg(method)
    normalize <- match.arg(normalize)
    if (!is.numeric(window) || length(window) != 1L ||
        !is.finite(window) || window < 0)
        stop("'window' must be a single number, 0 or larger")
    if (!is(param, "UniDecParam"))
        stop("'param' must be a UniDecParam object")
    .checkPeakSettingsOnly(object@param, param, "quantify()")
    x <- .alignMasses(lapply(object@results, function(r) r$mass),
        param@massBinSize)
    total <- .sumMasses(x, param@massBinSize, param@normalizeData)
    cfg <- .peakConfig(.paramToConfig(param))
    rows <- if (is.null(masses)) .pooledPeaks(total, x, param, cfg)
        else .ownMasses(masses, range(param@massRange, total[, "mass"]))
    ## One matrix (species by samples) per assay.
    assays <- list(height = .readSamples(x, rows$mass, .massHeights,
            method = method, window = window),
        area = .readSamples(x, rows$mass, .massAreas,
            range = .integrationRange(cfg)))
    assays <- lapply(assays, .normalizeSamples, method = normalize)
    SummarizedExperiment(assays = assays, rowData = rows,
        colData = .sampleData(object@spectra),
        metadata = list(method = method, normalize = normalize,
            window = window, massSum = total))
})

## Spectra variables of `sp` without the peaks data, one row per sample.
.sampleData <- function(sp) {
    spectraData(sp, columns = setdiff(spectraVariables(sp),
        ProtGenerics::peaksVariables(sp)))
}

## Put the mass distributions in `x` on one mass axis, the multiples of
## the mass bin, without changing intensities. The core starts and ends
## them at different masses, but on these multiples, give or take single
## precision. The one exception is a sample whose whole signal lies at an
## upper limit of massRange that is no multiple: it moves by up to half a
## bin. (make_grid() interpolates axes that are off by more than 0.001
## bins, which rounding alone exceeds for bins such as 0.1 Da, so heights
## can differ slightly from MetaUniDec's there.)
.alignMasses <- function(x, binsize) {
    lapply(x, function(m) {
        if (nrow(m))
            m[, "mass"] <- binsize * (round(m[1L, "mass"] / binsize) +
                seq_len(nrow(m)) - 1)
        m
    })
}

## Sum the mass distributions in `x`, as make_grid(); `x` comes from
## .alignMasses(). A distribution without intensity adds nothing: its
## axis is only a placeholder of the core. The sum is scaled to a maximum
## of 1 if the spectra were normalised (datanorm), else to the largest
## intensity of any sample.
.sumMasses <- function(x, binsize, datanorm = TRUE) {
    x <- x[vapply(x, function(m) any(m[, "intensity"] > 0), logical(1))]
    if (!length(x))
        return(cbind(mass = numeric(), intensity = numeric()))
    first <- vapply(x, function(m) round(m[1L, "mass"] / binsize),
        numeric(1))
    bins <- seq.int(min(first), max(first + vapply(x, nrow, integer(1))) - 1)
    total <- numeric(length(bins))
    for (k in seq_along(x)) {
        i <- first[k] - bins[1L] + seq_len(nrow(x[[k]]))
        total[i] <- total[i] + x[[k]][, "intensity"]
    }
    top <- if (datanorm) 1 else
        max(vapply(x, function(m) max(m[, "intensity"]), numeric(1)))
    cbind(mass = binsize * bins, intensity = total / max(total) * top)
}

## Peaks of the summed mass distribution `total` of the samples `x`: a
## DataFrame for rowData(), columns as in massPeaks(). `cfg` is the list
## of .peakConfig() for `param`.
.pooledPeaks <- function(total, x, param, cfg) {
    peaks <- if (nrow(total)) .pickPeaks(total, method = param@peakMethod,
        window = cfg$peakwindow, threshold = cfg$peakthresh,
        normthresh = cfg$normthresh, binsize = cfg$massbins,
        halfWindowSize = param@halfWindowSize, noise = param@noise,
        snr = param@snr, k = param@k)
        else data.frame(mass = numeric(), height = numeric())
    if (nrow(peaks)) {
        norm <- .normalizePeaks(peaks, total, cfg$peaknorm)
        peaks <- .peaksFwhm(norm$peaks, norm$mass)
        peaks$area <- .normalizeAreas(.massAreas(norm$mass, peaks$mass,
            .integrationRange(cfg)), cfg$peaknorm)
    }
    out <- .peakTable(peaks)[, c("mass", "height", "area", "fwhm",
        "fwhmLow", "fwhmHigh", "badFwhm")]
    out$sdMassSamples <- .sampleMassSd(x, out$mass, cfg$peakwindow,
        param@normalizeData)
    DataFrame(out, row.names = .massNames(out$mass), check.names = FALSE)
}

## Spread of each mass between samples, as peaks_error_replicates(): the
## mass at which each sample is largest within `window` of the peak, and
## the standard deviation of these masses weighted by the intensity
## there. As in UniDec, each sample is scaled to a maximum of 1 first if
## the spectra were normalised. NA if no sample has any intensity there
## (UniDec: 0).
.sampleMassSd <- function(x, masses, window, datanorm = TRUE) {
    vapply(masses, function(mass) {
        top <- vapply(x, function(m) {
            i <- .indexRange(m[, "mass"], mass + c(-1, 1) * window)
            y <- m[i, "intensity"]
            if (!length(y) || max(y) <= 0)
                return(c(0, 0))
            p <- which.max(y)
            c(m[i[p], "mass"],
                y[p] / if (datanorm) max(m[, "intensity"]) else 1)
        }, numeric(2))
        .weightedMeanSd(top[1L, ], top[2L, ])[2L]
    }, numeric(1))
}

## Masses given by the user, which must lie within `limits`, as a
## DataFrame for rowData().
.ownMasses <- function(masses, limits) {
    if (!is.numeric(masses) || !all(is.finite(masses)))
        stop("'masses' must be NULL or a numeric vector without missing ",
            "or infinite values")
    out <- masses < limits[1L] | masses > limits[2L]
    if (any(out))
        stop("'masses' outside the mass range (", limits[1L], " to ",
            limits[2L], " Da): ", paste(masses[out], collapse = ", "))
    nm <- .massNames(unname(masses))
    given <- names(masses)
    if (!is.null(given)) {
        ok <- !is.na(given) & nzchar(given)
        nm[ok] <- given[ok]
    }
    out <- DataFrame(mass = unname(as.numeric(masses)))
    rownames(out) <- nm
    out
}

## Row names for masses: at most three decimals, always with a point.
.massNames <- function(masses)
    vapply(round(masses, 3L), .configNumber, character(1))

## Apply `fun(distribution, masses, ...)`, which returns one value per
## mass, to every sample: a matrix, species by samples.
.readSamples <- function(x, masses, fun, ...) {
    out <- vapply(x, fun, numeric(length(masses)), masses = masses, ...)
    matrix(out, nrow = length(masses), ncol = length(x))
}

## Height of the mass distribution `x` at each of `masses`, as
## extract_height() and extract_localmax(): the point nearest to the mass
## or the largest point between those nearest to the ends of `window`; 0
## beyond the ends of `x`, but for a single-precision rounding step
## (masses taken from massPeaks()).
.massHeights <- function(x, masses, method = "height", window = 10) {
    m <- x[, "mass"]
    y <- x[, "intensity"]
    out <- numeric(length(masses))
    if (!length(m))
        return(out)
    tol <- m[length(m)] * 2^-22
    inside <- masses >= m[1L] - tol & masses <= m[length(m)] + tol
    at <- masses[inside]
    if (method == "height") {
        out[inside] <- y[.nearestUpper(m, at)]
        return(out)
    }
    first <- .nearestUpper(m, at - window)
    last <- .nearestUpper(m, at + window)
    out[inside] <- vapply(seq_along(at), function(p)
        max(0, y[seq.int(first[p], last[p])]), numeric(1))
    out
}

## Position in sorted `a` nearest to each of `x`, as the C core's
## nearfast(): ties go to the upper point (.nearest(): to the lower).
.nearestUpper <- function(a, x) {
    n <- length(a)
    if (n == 1L)
        return(rep(1L, length(x)))
    i <- pmin(pmax(findInterval(x, a), 1L), n - 1L)
    i + (abs(x - a[i]) >= abs(x - a[i + 1L]))
}

## Normalise a matrix (species by samples) as UniDec's exnorm (1 to 4:
## sampleMax, sampleSum, peakMax, peakSum; 0: none). Columns or rows
## without intensity stay 0.
.normalizeSamples <- function(v, method) {
    if (method == "none" || !length(v))
        return(v)
    margin <- if (startsWith(method, "sample")) 2L else 1L
    by <- apply(v, margin, if (endsWith(method, "Max")) max else sum)
    by[by <= 0] <- 1
    sweep(v, margin, by, "/")
}
