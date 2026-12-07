## Unit tests of the preprocessing steps (R/preprocess.R) on small
## synthetic inputs. Several mirror the cases of UniDec's own
## tests/test_tools_preprocessing.py; the parity against Python UniDec on
## real spectra is in test-parity.R.

pm <- function(mz, intensity) cbind(mz = mz, intensity = intensity)

test_that(".cropMz keeps both bounds", {
    x <- pm(0:4, c(1, 2, 3, 4, 5))
    expect_identical(unidecr:::.cropMz(x, 1, 3), x[2:4, ])
})

test_that(".thresholdIntensity keeps a value equal to the cutoff", {
    x <- pm(1:3, c(0.5, 1.0, 1.1))
    expect_equal(unidecr:::.thresholdIntensity(x, 1)[, "intensity"],
        c(0, 1, 1.1))
    expect_equal(unidecr:::.thresholdIntensity(pm(1:2, c(-1, 2)))[, 2],
        c(0, 2))
})

test_that(".normalizeIntensity scales to 1 and leaves zeros alone", {
    x <- pm(10:12, c(1, 2, 0.5))
    expect_equal(unidecr:::.normalizeIntensity(x)[, "intensity"],
        c(0.5, 1, 0.25))
    z <- pm(1:3, c(0, 0, 0))
    expect_identical(unidecr:::.normalizeIntensity(z), z)
})

test_that(".removeMiddleZeros keeps zeros next to signal and the ends", {
    x <- pm(1:9, c(0, 0, 0, 1, 0, 0, 0, 0, 0))
    expect_equal(unidecr:::.removeMiddleZeros(x)[, "mz"], c(1, 3, 4, 5, 9))
    expect_identical(unidecr:::.removeMiddleZeros(x[1:2, ]), x[1:2, ])
})

test_that(".removeDuplicateMz sums every group, including the last", {
    x <- pm(c(1, 1, 2, 3, 3), c(1, 2, 3, 4, 5))
    expect_equal(unidecr:::.removeDuplicateMz(x),
        pm(c(1, 2, 3), c(3, 3, 9)))
    ## Values equal in single precision count as duplicates.
    y <- pm(c(1000, 1000 + 1e-6), c(1, 1))
    expect_equal(nrow(unidecr:::.removeDuplicateMz(y)), 1L)
    ## Without duplicates the data come back unchanged.
    z <- pm(c(1.1, 2.2), c(1, 2))
    expect_identical(unidecr:::.removeDuplicateMz(z), z)
})

test_that(".gaussianFilter1d matches SciPy's gaussian_filter1d", {
    ## Reference values from scipy.ndimage.gaussian_filter1d(y, 1.3).
    y <- c(0, 1, 4, 2, 0, 0, 3)
    scipy <- c(0.8320091657959972, 1.4411310147349772, 1.924510082350445,
        1.6934021865619653, 1.200036301933036, 1.243448490407152,
        1.665462758216427)
    expect_equal(unidecr:::.gaussianFilter1d(y, 1.3), scipy,
        tolerance = 1e-14)
    ## A constant stays constant, also when the kernel is longer than y.
    expect_equal(unidecr:::.gaussianFilter1d(rep(3.5, 9), 5),
        rep(3.5, 9), tolerance = 1e-14)
})

test_that(".runningMinimum uses UniDec's asymmetric window", {
    y <- c(5, 4, 3, 2, 1, 2, 3)
    ## Window i - 2 to i + 1 (upper end excluded in Python's slice).
    expect_equal(unidecr:::.runningMinimum(y, 2), c(4, 3, 2, 1, 1, 1, 1))
    expect_error(unidecr:::.runningMinimum(y, 0.5), "at least 1")
})

test_that(".subtractBackground subtypes 0, 1 and 3", {
    x <- pm(1:5, c(2, 3, 7, 3, 2))
    bg <- function(...) unidecr:::.subtractBackground(x, ...)[, 2]
    expect_equal(bg(subtype = 0, subbuff = 1), c(0, 1, 5, 1, 0))
    ## Mean of the first point (2) and of point n - 1 (3).
    expect_equal(bg(subtype = 1, subbuff = 1),
        c(2, 3, 7, 3, 2) - (2 + (3 - 2) / 5 * 0:4))
    expect_equal(bg(subtype = 3, subbuff = 0.5), c(0, 0, 3.5, 0, 0))
    expect_error(bg(subtype = 6, subbuff = 1), "subtype")
})

test_that(".preprocessUniDec runs crop, background, normalisation", {
    x <- pm(1:5, c(2, 3, 6, 4, 9))
    cfg <- list(minmz = 2, maxmz = 4, subtype = 0, subbuff = 1)
    expect_equal(unidecr:::.preprocessUniDec(x, cfg),
        pm(2:4, c(0, 1, 1 / 3)))
    ## Defaults: no crop, no background, normalisation on.
    expect_equal(unidecr:::.preprocessUniDec(x)[, 2], c(2, 3, 6, 4, 9) / 9)
})

test_that(".preprocessUniDec stops on settings it cannot run", {
    x <- pm(1:5, c(2, 3, 6, 4, 9))
    expect_error(unidecr:::.preprocessUniDec(pm(1:3, c(0, 0, 0)),
        list(reductionpercent = -1)), "found no peaks")
    expect_error(unidecr:::.preprocessUniDec(x, list(isomode = 1)),
        "not implemented")
    expect_error(unidecr:::.preprocessUniDec(x, list(minmz = 10,
        maxmz = 20)), "no data points")
    expect_error(unidecr:::.preprocessUniDec(x, list(smashflag = 1)),
        "smashlist")
    expect_error(unidecr:::.preprocessUniDec(x, list(mzbins = 1,
        linflag = 5)), "linflag")
})

test_that(".readUniDecConfig reads numbers and strings", {
    f <- tempfile()
    writeLines(c("minmz 792.5", "subtype 2", "kernel some path", ""), f)
    cfg <- unidecr:::.readUniDecConfig(f)
    expect_identical(cfg$minmz, 792.5)
    expect_identical(cfg$subtype, 2)
    expect_identical(cfg$kernel, "some path")
})

test_that("MsCoreUtils smoothers keep a constant and the m/z values", {
    x <- pm(1:21, rep(2, 21))
    for (m in c("MovingAverage", "WeightedMovingAverage", "SavitzkyGolay")) {
        r <- unidecr:::.smoothIntensity(x, method = m, halfWindowSize = 3L)
        expect_identical(r[, "mz"], x[, "mz"], info = m)
        expect_equal(r[, "intensity"], rep(2, 21), info = m)
    }
    expect_error(unidecr:::.smoothIntensity(x, method = "nope"))
})

test_that("MsCoreUtils baselines are subtracted from the intensities", {
    ## Long enough for the default windows (TopHat, median: 100 points
    ## each side).
    x <- pm(1:501, 3 + c(numeric(249), 10, 20, 10, numeric(249)))
    for (m in c("SNIP", "TopHat", "ConvexHull", "median")) {
        r <- unidecr:::.subtractBackground(x, method = m)
        expect_identical(dim(r), dim(x), info = m)
        expect_identical(r[, "mz"], x[, "mz"], info = m)
        expect_true(r[251, "intensity"] > r[1, "intensity"], info = m)
    }
})

test_that("a negative reductionpercent keeps only the local maxima", {
    x <- pm(1:9, c(1, 5, 2, 2, 8, 3, 1, 1, 4))
    r <- unidecr:::.preprocessUniDec(x, list(reductionpercent = -1,
        linflag = 0))
    expect_equal(r, pm(c(2, 5, 9), c(5, 8, 4) / 8))
    ## A wider window drops the maximum at m/z 2, and intthresh drops
    ## the maxima below 0.7 of the largest intensity.
    r <- unidecr:::.preprocessUniDec(x, list(reductionpercent = -3,
        linflag = 0))
    expect_equal(r[, "mz"], c(5, 9))
    r <- unidecr:::.preprocessUniDec(x, list(reductionpercent = -1,
        intthresh = 0.7, linflag = 0))
    expect_equal(unname(r[, "mz"]), 5)
})
