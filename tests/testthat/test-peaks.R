## Peak picking (.pickPeaks), normalisation, FWHM and scores
## (R/peaks.R), and the whole pipeline (R/unidec_run.R).

mm <- function(mass, intensity) cbind(mass = mass, intensity = intensity)

test_that(".pickPeaks converts UniDec's window from Da to points", {
    x <- mm(seq(0, 80, by = 10), c(0, 5, 0, 0, 8, 0, 0, 0, 4))
    p <- unidecr:::.pickPeaks(x, window = 10, threshold = 0, binsize = 10)
    expect_equal(p$mass, c(10, 40, 80))
    p <- unidecr:::.pickPeaks(x, window = 30, threshold = 0, binsize = 10)
    expect_equal(p$mass, c(40, 80))
    ## Relative threshold (normthresh 1) and absolute (normthresh 0).
    p <- unidecr:::.pickPeaks(x, window = 10, threshold = 0.6,
        binsize = 10)
    expect_equal(p$mass, c(10, 40))
    p <- unidecr:::.pickPeaks(x, window = 10, threshold = 4.5,
        normthresh = 0, binsize = 10)
    expect_equal(p$mass, c(10, 40))
})

test_that("a threshold above 1 is relative to the noise level", {
    y <- c(rep(c(1, 2), 10), 50, rep(c(1, 2), 9), 3)
    x <- mm(seq_along(y) * 10, y)
    ## Sorted nonzero values: the one at 0-based position round(0.9 * 40)
    ## = 36 is 2, so a threshold of 2 means 2 * 2 = 4 in intensity.
    p <- unidecr:::.pickPeaks(x, window = 10, threshold = 2, binsize = 10)
    expect_equal(p$height, 50)
    p <- unidecr:::.pickPeaks(x, window = 10, threshold = 1.4,
        binsize = 10)
    expect_equal(p$height, c(50, 3))
})

test_that(".pickPeaks with localMaxima follows Spectra::pickPeaks", {
    y <- c(0, 2, 5, 2, 0, 1, 3, 1, 0, 0, 9, 4, 0)
    x <- mm(seq_along(y) * 10, y)
    p <- unidecr:::.pickPeaks(x, method = "localMaxima",
        halfWindowSize = 2L)
    l <- MsCoreUtils::localMaxima(y, hws = 2L)
    expect_equal(p$mass, x[l, "mass"])
    expect_equal(p$height, y[l])
    ## snr: only peaks above snr times the noise (MAD).
    n <- stats::mad(y)
    p <- unidecr:::.pickPeaks(x, method = "localMaxima", snr = 4 / n)
    expect_equal(p$height, c(5, 9))
    ## k > 0 refines the mass to the weighted mean of the neighbours.
    p <- unidecr:::.pickPeaks(x, method = "localMaxima", k = 1L)
    expect_equal(p$mass[1L], sum(c(20, 30, 40) * c(2, 5, 2)) / 9)
    expect_equal(p$height[1L], 5)
})

test_that(".normalizePeaks scales as UniDec's peaknorm", {
    p <- data.frame(mass = c(1, 2), height = c(2, 6))
    x <- mm(1:3, c(2, 6, 12))
    r <- unidecr:::.normalizePeaks(p, x, 1)
    expect_equal(r$peaks$height, c(2, 6) / 6 * 100)
    expect_equal(r$mass[, "intensity"], c(2, 6, 12) / 6 * 100)
    r <- unidecr:::.normalizePeaks(p, x, 2)
    expect_equal(r$peaks$height, c(25, 75))
    ## peaknorm 0: highest peak keeps its height relative to the maximum.
    r <- unidecr:::.normalizePeaks(p, x, 0)
    expect_equal(r$peaks$height, c(2, 6) / 0.5)
})

test_that(".peaksFwhm finds the half-height points and flags asymmetry", {
    ## Symmetric peak at 50: half height (5) is reached at 30 and 70.
    x <- mm(seq(0, 100, 10), c(0, 0, 2, 5, 8, 10, 8, 5, 2, 0, 0))
    p <- unidecr:::.peaksFwhm(data.frame(mass = 50, height = 10), x)
    expect_equal(c(p$fwhmLow, p$fwhmHigh, p$errorFWHM), c(30, 70, 40))
    expect_false(p$badFWHM)
    ## Long tail on the left: the low side is cut to 3 times the high.
    x <- mm(seq(0, 100, 10), c(1, 6, 6, 7, 7, 8, 8, 9, 10, 4, 0))
    p <- unidecr:::.peaksFwhm(data.frame(mass = 80, height = 10), x)
    expect_true(p$badFWHM)
    expect_equal(c(p$fwhmLow, p$fwhmHigh), c(80 - 10 * 3, 90))
})

test_that("score helpers follow UniDec", {
    expect_equal(unidecr:::.scoreMinimum(10, 4), 1)
    expect_equal(unidecr:::.scoreMinimum(10, 7.5), 0.5)
    expect_equal(unidecr:::.safeDivide(3, 0), 0)
    expect_equal(unidecr:::.weightedAvg(c(1, 3), c(0, 0)), 0)
    expect_equal(unidecr:::.weightedAvg(c(1, 3), c(1, 3)), 2.5)
    ## Charge-state score: a single maximum scores 1, a second rise is
    ## penalised by its area relative to the total.
    expect_equal(unidecr:::.csscore(matrix(c(1, 3, 1), 1L)), 1)
    expect_equal(unidecr:::.csscore(matrix(c(1, 4, 1, 2), 1L)),
        1 - 0.25 / 2)
    ## Peak shape: identical charge-state profiles score 1.
    ints <- cbind(c(1, 2, 1), c(2, 4, 2))
    expect_equal(unidecr:::.mscore(ints, 2), 1)
})

test_that(".scorePeaks returns no scores for no peaks", {
    r <- unidecr:::.scorePeaks(data.frame(mass = numeric(),
        height = numeric()), mm(1, 1), matrix(0, 1, 1), matrix(0, 1, 1),
        1, 1, 1L, unidecr:::.peakConfig(list()), 1)
    expect_identical(r$uniscore, 0)
})

test_that(".runUniDec runs the whole pipeline on a list configuration", {
    ref <- .readParityRef("groel")
    cfg <- unidecr:::.readUniDecConfig(ref$config)
    raw <- as.matrix(ref$raw)
    r <- unidecr:::.runUniDec(raw, cfg)
    expect_named(r, c("processed", "mass", "fit", "peaks", "rsquared",
        "uniscore", "core"))
    expect_identical(nrow(r$peaks), 1L)
    expect_equal(r$peaks$height, 100)
    expect_true(all(c("dscore", "mscore", "uscore", "fscore",
        "cs_score", "errorFWHM") %in% names(r$peaks)))
    ## The same peaks from the configuration file.
    r2 <- unidecr:::.runUniDec(raw, ref$config)
    expect_equal(r2$peaks, r$peaks)
    ## A smash list in the list configuration reaches the preprocessing
    ## only.
    cfg$smashflag <- 1
    cfg$smashlist <- matrix(c(11500, 20), 1L)
    expect_no_error(unidecr:::.runUniDec(raw, cfg))
    ## Other peak picking: every peak is still scored.
    r3 <- unidecr:::.runUniDec(raw, ref$config, peakMethod = "localMaxima",
        halfWindowSize = 50L, snr = 3)
    expect_true(nrow(r3$peaks) >= 1L)
    expect_false(anyNA(r3$peaks$dscore))
})

test_that("the core returns its grids for the scores", {
    ref <- .readParityRef("groel")
    res <- unidecr:::.runUniDecCore(ref$engineInput$mz,
        ref$engineInput$intensity, ref$config)
    cfg <- unidecr:::.readUniDecConfig(ref$config)
    nz <- cfg$endz - cfg$startz + 1
    expect_identical(res$charges, as.integer(seq(cfg$startz, cfg$endz)))
    expect_identical(dim(res$mzgrid), as.integer(c(nrow(ref$engineInput),
        nz)))
    expect_identical(dim(res$massgrid), as.integer(c(nrow(res$mass), nz)))
    ## Summed over charge states, the mass grid is the mass distribution.
    expect_equal(rowSums(res$massgrid), res$mass$intensity,
        tolerance = 1e-5)
})
