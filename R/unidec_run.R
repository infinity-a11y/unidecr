## The whole UniDec workflow for one spectrum, as Python UniDec's
## open_file() -> process_data() -> run_unidec() -> pick_peaks().

#' Run UniDec on one raw spectrum
#'
#' Internal. Preprocesses a raw spectrum (`.preprocessUniDec()`),
#' deconvolves it with the C core (`.runUniDecCore()`), then picks peaks
#' in the mass distribution (`.pickPeaks()`), normalises their heights
#' and scores them (`.peaksFwhm()`, `.scorePeaks()`), as Python UniDec
#' does.
#'
#' @param x peaks matrix: numeric matrix (or data frame) with columns
#'     `mz` and `intensity`, m/z in increasing order.
#'
#' @param config the path to a UniDec configuration file, or a named
#'     `list` of configuration keywords. Keywords not given take UniDec's
#'     defaults.
#'
#' @param peakMethod `character(1)`, the peak picking method of
#'     `.pickPeaks()`: `"unidec"` (default) uses the peak keywords of
#'     `config` (peakwindow, peakthresh, normthresh, massbins).
#'
#' @param preprocess `logical(1)`, run `.preprocessUniDec()` (default);
#'     `FALSE` hands `x` to the core as it is.
#'
#' @param smoothMethod,backgroundMethod `character(1)`, preprocessing
#'     methods of `.preprocessUniDec()`; `"unidec"` (default) as in UniDec.
#'
#' @param threads `integer(1)`, OpenMP threads for the core; see
#'     `.runUniDecCore()`.
#'
#' @param ... further arguments for `.pickPeaks()` with
#'     `peakMethod = "localMaxima"`.
#'
#' @return `list` with
#'     - `processed`: the preprocessed peaks matrix;
#'     - `mass`: `data.frame` (mass, intensity), the mass distribution as
#'       the core returns it (not normalised);
#'     - `fit`: `numeric`, the fit at the processed m/z values;
#'     - `peaks`: `data.frame`, one row per peak: mass, height
#'       (normalised by peaknorm), errorFWHM, fwhmLow, fwhmHigh, badFWHM,
#'       area, centroid, avgCharge, sdCharge, sdMass, dscore, mscore,
#'       uscore, fscore, cs_score;
#'     - `rsquared`, `uniscore`: `numeric(1)`;
#'     - `core`: the complete result of `.runUniDecCore()`.
#'
#' @noRd
.runUniDec <- function(x, config = list(), peakMethod = c("unidec",
    "localMaxima"), smoothMethod = "unidec", backgroundMethod = "unidec",
    preprocess = TRUE, threads = 1L, ...) {
    peakMethod <- match.arg(peakMethod)
    if (is.character(config)) {
        coreConfig <- config
        config <- .readUniDecConfig(config)
    } else {
        ## The core reads scalar keywords only; smashlist is used by the
        ## preprocessing alone, and unset (NA) m/z bounds only by the
        ## preprocessing.
        coreConfig <- config[setdiff(names(config), "smashlist")]
        unset <- vapply(coreConfig, function(v) length(v) == 1L && is.na(v),
            logical(1))
        coreConfig <- coreConfig[!unset]
    }
    processed <- if (preprocess) .preprocessUniDec(x, config,
        smoothMethod = smoothMethod, backgroundMethod = backgroundMethod)
        else .checkPeaksMatrix(x)
    if (nrow(processed) < 2L)
        stop("fewer than two data points to deconvolve; check 'mzRange' ",
            "and the other preprocessing settings")
    core <- .runUniDecCore(processed[, "mz"], processed[, "intensity"],
        coreConfig, threads = threads)
    pk <- .unidecPeaks(core, processed[, "mz"], config,
        method = peakMethod, ...)
    list(processed = processed, mass = core$mass, fit = core$fit,
        peaks = pk$peaks, rsquared = core$rsquared,
        uniscore = pk$uniscore, core = core)
}

## Pick, normalise and score peaks in the result of .runUniDecCore() for
## the spectrum with m/z values `mz`.
.unidecPeaks <- function(core, mz, config, method = "unidec", ...) {
    cfg <- .peakConfig(config)
    mass <- .checkMassMatrix(core$mass)
    peaks <- .pickPeaks(mass, method = method, window = cfg$peakwindow,
        threshold = cfg$peakthresh, normthresh = cfg$normthresh,
        binsize = cfg$massbins, ...)
    if (!nrow(peaks))
        return(list(peaks = peaks, uniscore = 0))
    if (!length(core$massgrid) || !length(core$mzgrid))
        stop("peak scores need the core's grids, which it keeps only ",
            "with rawflag 0 or 1")
    norm <- .normalizePeaks(peaks, mass, cfg$peaknorm)
    peaks <- .peaksFwhm(norm$peaks, norm$mass)
    peaks <- .measurePeaks(peaks, norm$mass, core$massgrid, core$mzgrid,
        mz, core$charges, cfg)
    .scorePeaks(peaks, norm$mass, core$massgrid, core$mzgrid, mz,
        core$fit, core$charges, cfg, core$rsquared)
}
