## Code copied from: UniDec v.7.0.3 (Python, ported to R; license in
## inst/COPYRIGHTS). Assisted-by: Claude
##
## Combine the scans of a sample into one spectrum: .combinePeaks() and
## .medianResolution() are a port of merge_spectra() and
## get_resolution() (UniDec v.7.0.3, unidec/modules/mzMLimporter.py),
## which UniDec uses when it opens an mzML file. combineScans() and the
## other helpers are unidecr's own.

#' Combine the scans of each sample into one spectrum
#'
#' @description
#' `combineScans()` sums (or averages) the scans of each sample in a
#' [Spectra::Spectra] object, so that [deconvoluteUniDec()] gets one spectrum
#' per sample. The scans do not need to share their m/z values, as is
#' the case for time-of-flight data whose m/z values change from scan to
#' scan or whose zero intensities were left out: every scan is first put
#' on a common m/z axis by linear interpolation, as UniDec does for mzML
#' files.
#'
#' With `mzBinSize = 0` the axis has a constant resolution (the spacing
#' grows with m/z), the median resolution of the sample's scan with the
#' most data points, and a sample with a single scan keeps its data
#' points. A positive `mzBinSize` gives an even spacing at multiples of
#' `mzBinSize`. Fewer points make the deconvolution faster, but
#' interpolation only reads the scans at the points of the axis, so keep
#' `mzBinSize` well below the width of a peak.
#'
#' To combine only a part of a run, select the scans first, for example
#' with [Spectra::filterRt()], and remove scans of other functions, such
#' as lock mass scans. Scans of different MS levels or polarities in one
#' sample are an error.
#'
#' `Spectra::combineSpectra()` instead groups data points with similar
#' m/z values. That suits centroided data. With profile data whose m/z
#' values shift by as much as the distance between data points, the
#' groups either stay separate or run into each other.
#'
#' @details
#' Outside its m/z range a scan counts as zero. Between two data points
#' it is interpolated, however far apart they are. Files that leave out
#' zero intensities must therefore keep the zeros next to the signal.
#' Scans without at least two different m/z values add nothing; missing
#' or infinite values are an error, as in [deconvoluteUniDec()].
#'
#' Processing steps queued on `object` are applied to each scan before
#' the scans are combined. Run [preprocessUniDec()] after
#' `combineScans()`, not before.
#'
#' @param object a [Spectra::Spectra] object with profile data.
#'
#' @param f the sample of each scan: a `factor` or vector with one value
#'     per spectrum in `object`. By default the data origin, i.e. each
#'     file is one sample.
#'
#' @param mzBinSize `numeric(1)`, spacing of the common m/z axis; 0
#'     (default) takes it from the data.
#'
#' @param FUN `character(1)`, `"sum"` (default, as UniDec) or `"mean"`,
#'     the sum divided by the number of scans of the sample, empty scans
#'     included. With UniDec's default normalisation both give the same
#'     deconvolution; they differ in the intensity scale.
#'
#' @return A `Spectra` object in memory with one spectrum per sample, in
#'     the order in which the samples first appear, or of the levels if
#'     `f` is a `factor`. Spectra variables with one value for all scans
#'     of a sample are kept; others, usually the retention time, are
#'     `NA` for that sample. List variables that differ within any
#'     sample are left out. A sample without any data points gives an
#'     empty spectrum.
#'
#' @seealso [deconvoluteUniDec()]
#'
#' @examples
#' ## Two samples with three scans each; the m/z axis shifts a little
#' ## from scan to scan.
#' scan <- function(shift, mass) {
#'     mz <- seq(900, 2200, by = 0.5) + shift
#'     centres <- (mass + 10:20 * 1.007276467) / 10:20
#'     cbind(mz = mz, intensity = rowSums(sapply(centres, function(m)
#'         exp(-(mz - m)^2 / (2 * 1.5^2)))))
#' }
#' pk <- Map(scan, c(0, 0.1, 0.2, 0, 0.1, 0.2), rep(c(20000, 18000),
#'     each = 3))
#' sd <- S4Vectors::DataFrame(msLevel = rep(1L, 6), rtime = 1:6,
#'     sample = rep(c("A", "B"), each = 3))
#' sd$mz <- lapply(pk, function(x) x[, "mz"])
#' sd$intensity <- lapply(pk, function(x) x[, "intensity"])
#' sp <- Spectra::Spectra(sd)
#'
#' sps <- combineScans(sp, f = sp$sample)
#' sps$sample
#'
#' p <- UniDecParam(chargeRange = c(5, 30), massRange = c(10000, 30000))
#' massPeaks(deconvoluteUniDec(sps, p), spectraVariables = "sample")
#'
#' ## Only a part of the run, on an even m/z axis:
#' part <- Spectra::filterRt(sp, c(2, 5))
#' combineScans(part, f = part$sample, mzBinSize = 0.25)
#'
#' @importFrom BiocParallel SerialParam
#'
#' @importMethodsFrom ProtGenerics dataOrigin
#'
#' @export
combineScans <- function(object, f = dataOrigin(object), mzBinSize = 0,
    FUN = c("sum", "mean")) {
    if (!is(object, "Spectra"))
        stop("'object' must be a Spectra object")
    FUN <- match.arg(FUN)
    if (!is.numeric(mzBinSize) || length(mzBinSize) != 1L ||
        !is.finite(mzBinSize) || mzBinSize < 0)
        stop("'mzBinSize' must be one number, 0 or larger")
    f <- .sampleFactor(f, length(object))
    .checkScans(object, f)
    ## Sample by sample, so that only one sample's scans are in memory.
    peaks <- lapply(levels(f), function(s) {
        x <- as.list(peaksData(object[which(f == s)],
            columns = c("mz", "intensity"), BPPARAM = SerialParam()))
        if (!all(vapply(x, function(p) all(is.finite(p)), logical(1))))
            stop("the scans of sample '", s, "' must not contain missing ",
                "or infinite values")
        .combinePeaks(x, mzBinSize, FUN)
    })
    first <- match(levels(f), f)
    .resultSpectra(object[first], peaks,
        extra = .variedVariables(object, f, first))
}

## The samples as a factor without unused levels, in order of first
## appearance unless `f` is a factor already.
.sampleFactor <- function(f, n) {
    if (length(f) != n)
        stop("'f' must have one value per spectrum in 'object'")
    if (anyNA(f))
        stop("'f' has missing values; give the sample of each scan with ",
            "'f' (by default it is the data origin, which spectra ",
            "created in R do not have)")
    if (is.factor(f)) droplevels(f) else factor(f, levels = unique(f))
}

## Stop or warn about scans that should not be combined.
.checkScans <- function(object, f) {
    several <- function(v) levels(f)[vapply(split(v, f), function(u)
        length(unique(u[!is.na(u)])) > 1L, logical(1))]
    mixed <- several(object$msLevel)
    if (length(mixed))
        stop("sample '", mixed[1L], "' has scans of more than one MS ",
            "level; select one, for example with ",
            "Spectra::filterMsLevel()")
    mixed <- several(object$polarity)
    if (length(mixed))
        stop("sample '", mixed[1L], "' has scans of more than one ",
            "polarity; select one, for example with ",
            "Spectra::filterPolarity()")
    if (any(object$centroided %in% TRUE))
        warning("combineScans() interpolates and needs profile data, but ",
            "some spectra are marked as centroided")
    if (.hasUniDecPreprocessing(object))
        warning("UniDec preprocessing is queued and runs on each scan ",
            "before the scans are combined; call preprocessUniDec() ",
            "after combineScans()")
}

## Combine a list of peaks matrices into one (merge_spectra() with type
## "Interpolate"). UniDec starts an even axis at the lowest m/z; here it
## lies on multiples of `binsize`, as in .linearizeMz(), so that samples
## share their m/z values.
.combinePeaks <- function(x, binsize = 0, fun = "sum") {
    scans <- length(x)
    if (scans == 1L && binsize == 0)
        return(x[[1L]])
    empty <- x[[1L]][0L, , drop = FALSE]
    x <- x[vapply(x, function(p) nrow(p) > 1L &&
        p[nrow(p), "mz"] > p[1L, "mz"], logical(1))]
    if (!length(x))
        return(empty)
    fullest <- x[[which.max(vapply(x, nrow, integer(1)))]]
    first <- min(vapply(x, function(p) p[1L, "mz"], numeric(1)))
    last <- max(vapply(x, function(p) p[nrow(p), "mz"], numeric(1)))
    axis <- if (binsize > 0)
        .evenAxis(first, last, binsize)
        else .nonlinearAxis(first, last, .medianResolution(fullest))
    y <- numeric(length(axis))
    for (p in x)
        y <- y + stats::approx(p[, "mz"], p[, "intensity"], xout = axis,
            yleft = 0, yright = 0, ties = "ordered")$y
    cbind(mz = axis, intensity = if (fun == "mean") y / scans else y)
}

## Multiples of `binsize` from `first` to `last`, both included.
.evenAxis <- function(first, last, binsize) {
    k <- c(ceiling(first / binsize), floor(last / binsize))
    if (k[2L] <= k[1L])
        stop("'mzBinSize' is larger than the m/z range of the scans")
    seq(k[1L], k[2L]) * binsize
}

## Median of m/z over the distance to the previous point
## (get_resolution()).
.medianResolution <- function(x) {
    d <- diff(x[, "mz"])
    ok <- d > 0
    stats::median(x[-1L, "mz"][ok] / d[ok])
}

## Spectra variables that differ between the scans of a sample, with one
## value per sample: NA where they differ. List variables are dropped
## (NULL).
.variedVariables <- function(object, f, first) {
    vars <- setdiff(spectraVariables(object),
        c(ProtGenerics::peaksVariables(object), "mz", "intensity",
            "dataStorage", "centroided"))
    sd <- spectraData(object, columns = vars)
    out <- list()
    for (nm in vars) {
        v <- sd[[nm]]
        if (is(v, "Rle"))
            v <- as.vector(v)
        plain <- is.atomic(v)
        same <- vapply(split(if (plain) v else as.list(v), f), function(u)
            length(unique(u)) == 1L, logical(1), USE.NAMES = FALSE)
        if (!all(same))
            out[nm] <- list(if (plain) replace(v[first], !same, NA))
    }
    out
}
