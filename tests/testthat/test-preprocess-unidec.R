## Ports of the cases in UniDec's tests/test_tools_preprocessing.py
## that apply to the release unidecr is pinned to. Cases for code that
## is not ported (calls to the native binary, peak detection) or for
## behaviour added after that release are left out. Expected values are
## the ones in the Python tests.

pm <- function(mz, intensity) cbind(mz = mz, intensity = intensity)
cfg0 <- list(subbuff = 0, smooth = 0, mzbins = 0, intthresh = 0,
    subtype = 0, detectoreffva = 0, linflag = 0, reductionpercent = 0,
    smashflag = 0, datanorm = 0)
cfg <- function(...) utils::modifyList(cfg0, list(...))

test_that("normalisation scales to 1 and keeps zero spectra finite", {
    x <- pm(10:12, c(2, 4, 1))
    expect_equal(unidecr:::.normalizeIntensity(x), pm(10:12,
        c(0.5, 1, 0.25)))
    for (z in list(pm(10:11, c(0, 0)), pm(10, 0))) {
        r <- unidecr:::.normalizeIntensity(z)
        expect_equal(unname(r[, "intensity"]), numeric(nrow(z)))
        expect_true(all(is.finite(r)))
    }
})

test_that("integration splits a fractional point between neighbours", {
    r <- unidecr:::.integrateOnAxis(pm(1.5, 0.5), 0:3)
    expect_equal(r, c(0, 0.25, 0.25, 0))
})

test_that("linearisation gives UniDec's values in every mode", {
    x <- pm(1:5, c(10, 20, 30, 40, 50))
    expected <- list(
        "0" = pm(1:4, c(0, 20, 30, 0)),
        "1" = pm(c(1, 2, 4), c(0, 35, 15)),
        "3" = pm(1:4, c(10, 20, 30, 40)),
        "4" = pm(c(1, 2, 4), c(10, 20, 40)))
    for (mode in names(expected))
        expect_equal(unname(unidecr:::.linearizeMz(x, 1, as.numeric(mode))),
            unname(expected[[mode]]), info = mode)
})

test_that("linear interpolation reproduces a linear signal", {
    x <- pm(c(0, 0.7, 2.2, 4), c(1, 2.4, 5.4, 9))
    r <- unidecr:::.linearizeMz(x, 1, 3)
    expect_equal(r[, "intensity"], 2 * r[, "mz"] + 1)
})

test_that("linearisation returns empty and single-point data as is", {
    for (x in list(pm(numeric(), numeric()), pm(10, 3)))
        for (mode in c(0, 1, 3, 4))
            expect_identical(unidecr:::.linearizeMz(x, 1, mode), x)
})

test_that("duplicate m/z values are summed, including the last group", {
    x <- pm(c(1, 1, 2, 3, 3), c(2, 3, 5, 7, 11))
    expect_equal(unidecr:::.removeDuplicateMz(x), pm(1:3, c(5, 5, 18)))
})

test_that("cropping keeps both bounds", {
    x <- pm(0:4, 0:4)
    expect_identical(unidecr:::.cropMz(x, 1, 3), x[2:4, ])
})

test_that("the threshold keeps a value equal to the cutoff", {
    x <- pm(0:2, c(0.9, 1, 1.1))
    expect_equal(unidecr:::.thresholdIntensity(x, 1)[, "intensity"],
        c(0, 1, 1.1))
})

test_that("the pipeline crops, subtracts, normalises, then thresholds", {
    x <- pm(0:4, c(100, 2, 4, 6, 100))
    r <- unidecr:::.preprocessUniDec(x, cfg(minmz = 1, maxmz = 3,
        subbuff = 1, subtype = 0, datanorm = 1, intthresh = 0.5))
    expect_equal(r, pm(1:3, c(0, 0.5, 1)))
})

test_that("the pipeline with every step off returns the input", {
    x <- pm(1:2, c(2, 4))
    expect_equal(unidecr:::.preprocessUniDec(x, cfg()), x)
    expect_equal(unidecr:::.preprocessUniDec(x,
        cfg(datanorm = 1))[, "intensity"], c(0.5, 1))
})

test_that("detector correction follows the efficiency formula", {
    x <- pm(c(1000, 2000, 4000), c(2, 4, 8))
    eff <- 1 - exp(-1620 * (2 / x[, "mz"])^1.75)
    r <- unidecr:::.correctDetectorEfficiency(x, 2)
    expect_identical(r[, "mz"], x[, "mz"])
    expect_equal(r[, "intensity"], c(2, 4, 8) / eff)
})

test_that("Gaussian smoothing keeps a constant signal", {
    x <- pm(0:8, rep(3.5, 9))
    expect_equal(unidecr:::.smoothIntensity(x, sigma = 1.5)[, "intensity"],
        rep(3.5, 9), tolerance = 1e-12)
})

test_that("smash zeros only points strictly inside the window", {
    x <- pm(0:4, rep(1, 5))
    expect_equal(unidecr:::.smashMz(x, 2, 1)[, "intensity"],
        c(1, 1, 0, 1, 1))
})

test_that("data reduction zeros values below the percentile cutoff", {
    x <- pm(0:4, 1:5)
    expect_equal(unidecr:::.reduceData(x, 40)[, "intensity"],
        c(0, 0, 3, 4, 5))
})

test_that("each background algorithm flattens a constant and keeps a peak", {
    constant <- pm(0:100, rep(5, 101))
    peak <- constant
    peak[51, "intensity"] <- 10
    sub <- function(x, subtype, subbuff)
        unidecr:::.subtractBackground(x, subtype = subtype,
            subbuff = subbuff)[, "intensity"]
    ## Subtypes as dataprep() calls them: 0 minimum, 1 line, 2 curved,
    ## 3 relative constant, 4 polynomial, 5 Savitzky-Golay.
    algorithms <- list(c(0, 1), c(1, 5), c(2, 5), c(3, 0.5), c(4, 1),
        c(5, 5))
    for (a in algorithms) {
        info <- paste("subtype", a[1])
        r <- sub(constant, a[1], a[2])
        expect_equal(r, rep(if (a[1] == 3) 2.5 else 0, 101),
            tolerance = 1e-12, info = info)
        r <- sub(peak, a[1], a[2])
        expect_equal(r[c(1, 101)], c(0, 0), tolerance = 1e-10,
            info = info)
        if (a[1] == 5) {
            expect_identical(which.max(r), 51L, info = info)
            expect_true(r[51] > 0 && r[51] < 5, info = info)
        } else {
            expect_equal(r[51], 5, tolerance = 1e-10, info = info)
        }
    }
})
