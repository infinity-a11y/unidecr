## Helpers for the parity tests against Python UniDec.
##
## The reference files in tests/testthat/ref/ are written by
## tools/parity/make_references.py, which is run by hand (never in CI).
## See tools/parity/README.md.

.parityDir <- function(...) test_path("ref", ...)

.paritySpectra <- function() {
    d <- list.dirs(.parityDir(), full.names = FALSE, recursive = FALSE)
    sort(d)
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
        mass = .readGz(file.path(d, "mass.txt.gz")),
        fit = .readGz(file.path(d, "fit.txt.gz")),
        peaks = utils::read.delim(file.path(d, "peaks.tsv")),
        rsquared = as.numeric(summ[, "RSquared"]),
        uniscore = as.numeric(summ[, "UniScore"]),
        npeaks = as.integer(summ[, "NumPeaks"])
    )
}

## The function that runs unidecr on a reference spectrum, or NULL while
## the engine binding does not exist. Contract for the future internal
## .parityRun(raw, config): `raw` is the m/z-intensity data frame and
## `config` the path to UniDec's config.dat; it returns a list with the
## same elements as .readParityRef() (processed, mass, fit, peaks,
## rsquared, uniscore).
.parityEngine <- function() {
    ns <- asNamespace("unidecr")
    if (exists(".parityRun", envir = ns, inherits = FALSE))
        get(".parityRun", envir = ns)
    else NULL
}

## Largest absolute difference relative to the reference maximum. Used for
## spectra because single-precision floats and different compilers give
## tiny differences that a plain all.equal() would flag.
.maxRelDiff <- function(obs, ref) {
    max(abs(obs - ref)) / max(abs(ref))
}
