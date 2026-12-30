## Helpers for the parity tests against Python UniDec.
##
## The reference files in tests/testthat/ref/ are written by
## tools/parity/make_references.py, which is run by hand (never in CI).
## See tools/parity/README.md.

.parityDir <- function(...) test_path("ref", ...)

.paritySpectra <- function() {
    d <- list.dirs(.parityDir(), full.names = FALSE, recursive = FALSE)
    sort(setdiff(d, c("prep", "match", "quantify")))
}

## Preprocessing variants in ref/prep/ (make_references.py --prep): the
## same example spectra with further preprocessing settings switched on.
.parityPrepVariants <- function() {
    d <- list.dirs(.parityDir("prep"), full.names = FALSE,
        recursive = FALSE)
    sort(d)
}

## Raw input, configuration and expected output of one variant. The
## settings in variant.dcf are applied over config.dat, because UniDec's
## configuration file does not store all of them (detectoreffva,
## smashlist).
.readPrepVariant <- function(name) {
    d <- .parityDir("prep", name)
    v <- read.dcf(file.path(d, "variant.dcf"))
    base <- v[, "Base"]
    config <- unidecr:::.readUniDecConfig(file.path(d, "config.dat"))
    for (k in setdiff(colnames(v), "Base")) {
        val <- as.numeric(strsplit(v[, k], " ")[[1L]])
        config[[k]] <- if (k == "smashlist") matrix(val, ncol = 2L,
            byrow = TRUE) else val
    }
    list(raw = .readGz(.parityDir(base, "input_raw.txt.gz")),
        config = config,
        processed = .readGz(file.path(d, "input_processed.txt.gz")))
}

## Species matching cases in ref/match/ (make_references.py --match).
.parityMatchCases <- function() {
    sort(list.dirs(.parityDir("match"), full.names = FALSE,
        recursive = FALSE))
}

.readMatchCase <- function(name) {
    d <- .parityDir("match", name)
    v <- read.dcf(file.path(d, "case.dcf"))
    m <- utils::read.delim(file.path(d, "matches.tsv"))
    list(species = utils::read.delim(file.path(d, "species.tsv")),
        isolated = as.logical(v[, "Isolated"]),
        tolerance = as.numeric(v[, "Tolerance"]),
        combinations = as.integer(v[, "Combinations"]),
        matches = m,
        counts = as.matrix(m[, grep("^n[0-9]+$", colnames(m)),
            drop = FALSE]))
}

## A comparison of samples in ref/quantify/ (make_references.py
## --quantify): the settings, the samples, the peaks on their sum, the
## height of each peak in every sample and the areas.
.readQuantifyCase <- function(name) {
    d <- .parityDir("quantify", name)
    areas <- .readGz(file.path(d, "areas.txt.gz"))
    list(param = readUniDecConfig(file.path(d, "config.dat")),
        samples = colnames(areas)[-1L],
        peaks = utils::read.delim(file.path(d, "peaks.tsv")),
        heights = .readGz(file.path(d, "heights.txt.gz")),
        areas = areas)
}

.readGz <- function(file) {
    utils::read.delim(file, colClasses = "numeric")
}

## Read all reference files of one spectrum into a list.
.readParityRef <- function(name) {
    d <- .parityDir(name)
    summ <- read.dcf(file.path(d, "summary.dcf"))
    list(
        config = file.path(d, "config.dat"),
        raw = .readGz(file.path(d, "input_raw.txt.gz")),
        processed = .readGz(file.path(d, "input_processed.txt.gz")),
        engineInput = .readGz(file.path(d, "engine_input.txt.gz")),
        mass = .readGz(file.path(d, "mass.txt.gz")),
        fit = .readGz(file.path(d, "fit.txt.gz")),
        peaks = utils::read.delim(file.path(d, "peaks.tsv")),
        params = utils::read.delim(file.path(d, "peakparams.tsv")),
        rsquared = as.numeric(summ[, "RSquared"]),
        uniscore = as.numeric(summ[, "UniScore"]),
        npeaks = as.integer(summ[, "NumPeaks"]),
        massSensitivity = as.numeric(summ[, "MassSensitivity"]),
        fitSensitivity = as.numeric(summ[, "FitSensitivity"]),
        decimalsSensitivity = as.numeric(summ[, "DecimalsSensitivity"])
    )
}

## Internal unidecr function `name`, or NULL while it does not exist.
## Contracts (all internal, none exported):
## - .parityPreprocess(raw, config): `raw` is the m/z-intensity data frame
##   of input_raw, `config` the path to UniDec's config.dat. Returns the
##   processed spectrum as a data frame (mz, intensity).
## - .parityCore(input, config): runs the deconvolution core on `input`
##   (data frame mz, intensity; the exact engine_input). Returns a list
##   with `mass` (data frame mass, intensity, trimmed like the core's
##   _mass.txt), `fit` (numeric, one value per input point) and
##   `rsquared`.
## - .parityRun(raw, config, preprocess): the whole pipeline from raw
##   data, or without the preprocessing from engine_input. Returns a
##   list with the elements of .readParityRef() it produces (processed,
##   mass, fit, peaks, rsquared, uniscore).
.parityFun <- function(name) {
    if (exists(name, envir = .parityAdapters, inherits = FALSE))
        return(get(name, envir = .parityAdapters))
    ns <- asNamespace("unidecr")
    if (exists(name, envir = ns, inherits = FALSE))
        get(name, envir = ns)
    else NULL
}

## Adapters from the contracts above to the internal functions that
## exist so far. They live in the tests, not in the package.
.parityAdapters <- new.env(parent = emptyenv())

.parityAdapters$.parityCore <- function(input, config) {
    res <- unidecr:::.runUniDecCore(input$mz, input$intensity, config)
    list(mass = res$mass, fit = res$fit, rsquared = res$rsquared)
}

## Match the mass axes of `obs` and `ref` (data frames with columns mass
## and intensity). The core drops the edges of the mass axis where the
## signal falls below a cutoff, so a platform that rounds differently
## can keep a few points more or fewer at the edges (BSA on Windows: 4).
## Returns the indices of the shared masses in both and the largest
## reference intensity, relative to the maximum, on unshared points.
.sharedMassAxis <- function(obs, ref, digits = 3L) {
    k <- match(round(ref$mass, digits), round(obs$mass, digits))
    shared <- !is.na(k)
    dropped <- ref$intensity[!shared]
    list(obs = k[shared], ref = which(shared),
        unsharedRef = sum(!shared),
        unsharedObs = nrow(obs) - sum(shared),
        unsharedMax = if (length(dropped))
            max(abs(dropped)) / max(abs(ref$intensity)) else 0)
}

## Largest absolute difference relative to the reference maximum. Used for
## spectra because single-precision floats and different compilers give
## tiny differences that a plain all.equal() would flag.
.maxRelDiff <- function(obs, ref) {
    max(abs(obs - ref)) / max(abs(ref))
}

## Tolerance for the core output of one spectrum. `sensitivity`
## is how much the reference engine's output moved when every input
## intensity was nudged by one float32 step (summary.dcf). A different
## compiler, FFTW plan or platform rounds differently, which acts like
## such a nudge, so the tolerance is a multiple of it. The floor covers
## well-conditioned spectra, where the six-decimal text output of the
## core and platform differences dominate.
.PARITY_FACTOR <- 5
.PARITY_FLOOR <- 1e-3
.coreTolerance <- function(sensitivity) {
    max(.PARITY_FLOOR, .PARITY_FACTOR * sensitivity)
}
