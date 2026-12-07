## Test hooks for the parity tests against Python UniDec
## (tests/testthat/test-parity.R, D-012). Internal, not exported.

## Preprocessing of a raw spectrum with a UniDec configuration. `raw` is
## a data frame (mz, intensity); `config` the path to UniDec's
## config.dat or a named list of keywords. Returns the processed
## spectrum as a data frame with the same columns.
.parityPreprocess <- function(raw, config) {
    if (is.character(config))
        config <- .readUniDecConfig(config)
    x <- .preprocessUniDec(as.matrix(raw[, c("mz", "intensity")]), config)
    data.frame(mz = x[, "mz"], intensity = x[, "intensity"])
}

## The whole pipeline from a raw spectrum (data frame mz, intensity):
## preprocessing, deconvolution, peak picking and scores.
.parityRun <- function(raw, config) {
    res <- .runUniDec(as.matrix(raw[, c("mz", "intensity")]), config)
    list(processed = data.frame(mz = res$processed[, "mz"],
            intensity = res$processed[, "intensity"]),
        mass = res$mass, fit = res$fit, peaks = res$peaks,
        rsquared = res$rsquared, uniscore = res$uniscore)
}
