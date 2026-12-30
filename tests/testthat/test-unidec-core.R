## Internal binding to the UniDec deconvolution core
## (R/unidec_core.R, src/unidec_core.cpp).

## A noise-free spectrum of one protein: charge states 15 to 25 of a
## 50 kDa mass, Gaussian peaks of 2 Th FWHM.
.toySpectrum <- function(mass = 50000, z = 15:25, fwhm = 2) {
    proton <- 1.007276467
    mz <- seq(1800, 3600, by = 0.5)
    centres <- (mass + z * proton) / z
    weights <- dnorm(z, mean = 20, sd = 3)
    sigma <- fwhm / 2.35482
    intensity <- rowSums(vapply(seq_along(z), function(i)
        weights[i] * exp(-(mz - centres[i])^2 / (2 * sigma^2)),
        numeric(length(mz))))
    list(mz = mz, intensity = intensity / max(intensity))
}

.toyConfig <- list(startz = 5, endz = 40, masslb = 20000,
    massub = 100000, massbins = 10, mzsig = 2, psfun = 0, numit = 50,
    peakwindow = 500, peakthresh = 0.1)

test_that(".runUniDecCore recovers the mass of a simulated protein", {
    sp <- .toySpectrum()
    res <- unidecr:::.runUniDecCore(sp$mz, sp$intensity, .toyConfig)
    expect_named(res, c("mass", "fit", "baseline", "peaks", "charges",
        "mzgrid", "massgrid", "rsquared", "uniscore", "error",
        "iterations"))
    expect_s3_class(res$mass, "data.frame")
    expect_named(res$mass, c("mass", "intensity"))
    expect_true(nrow(res$mass) > 0L)
    expect_length(res$fit, length(sp$mz))
    expect_named(res$peaks, c("mass", "height", "dscore"))
    top <- res$mass$mass[which.max(res$mass$intensity)]
    expect_lt(abs(top - 50000), 20)
    expect_true(any(abs(res$peaks$mass - 50000) < 20))
    expect_gt(res$rsquared, 0.9)
    expect_true(res$iterations >= 1L)
})

test_that("a config file and the same keywords as a list agree", {
    sp <- .toySpectrum()
    f <- tempfile(fileext = ".dat")
    on.exit(unlink(f))
    unidecr:::.writeUniDecConfig(.toyConfig, f)
    a <- unidecr:::.runUniDecCore(sp$mz, sp$intensity, f)
    b <- unidecr:::.runUniDecCore(sp$mz, sp$intensity, .toyConfig)
    expect_identical(a, b)
})

test_that(".runUniDecCore checks its arguments", {
    sp <- .toySpectrum()
    run <- unidecr:::.runUniDecCore
    expect_error(run(sp$mz, sp$intensity[-1], .toyConfig), "same length")
    expect_error(run(rev(sp$mz), sp$intensity, .toyConfig), "increasing")
    expect_error(run(c(sp$mz[-1], NA), sp$intensity, .toyConfig),
        "missing")
    expect_error(run(sp$mz, sp$intensity, tempfile()), "config")
    expect_error(run(sp$mz, sp$intensity, list(1)), "unique names")
    expect_error(run(sp$mz, sp$intensity, list(numit = 1:2)),
        "single number")
    ## LoadConfig() itself prints a note for imflag = 1.
    expect_error(capture.output(run(sp$mz, sp$intensity,
        list(imflag = 1))), "not supported")
})

test_that("verbose only adds progress output to the R console", {
    sp <- .toySpectrum()
    expect_silent(quiet <- unidecr:::.runUniDecCore(sp$mz, sp$intensity,
        .toyConfig))
    expect_output(loud <- unidecr:::.runUniDecCore(sp$mz, sp$intensity,
        .toyConfig, verbose = TRUE))
    expect_identical(quiet, loud)
})

test_that("compiled functions cannot be called by a name as text", {
    expect_error(.Call("_unidecr_ompAvailable", PACKAGE = "unidecr"),
        "not available for .Call()", fixed = TRUE)
    expect_type(unidecr:::.ompAvailable(), "logical")
})

test_that("the core is built without DoubleDec and says so", {
    sp <- .toySpectrum()
    expect_error(unidecr:::.runUniDecCore(sp$mz, sp$intensity,
        c(.toyConfig, doubledec = 1)), "error code 16")
})

test_that("a tall peak does not change weak signals at higher m/z", {
    ## The point smoothing keeps one running sum along the m/z axis, in
    ## which the rounding error of a tall peak must not remain. The gap
    ## between the two signals is wider than anything the core connects.
    mz <- seq(800, 3000, by = 0.5)
    centres <- 50000 / (18:22) + 1.007276467
    weak <- 1e-4 * rowSums(vapply(centres, function(m)
        exp(-(mz - m)^2 / 2), numeric(length(mz))))
    weak[mz < 2000] <- 0
    tall <- exp(-(mz - 1000.3)^2 / 2) * (mz < 1100)
    ## A negative number of iterations switches off the stop test, which
    ## looks at the whole spectrum.
    config <- list(startz = 10, endz = 30, masslb = 5000,
        massub = 100000, massbins = 10, mzsig = 2, psfun = 0, zzsig = 1,
        psig = 1, numit = -5, rawflag = 1, linflag = 2)
    run <- function(intensity)
        unidecr:::.runUniDecCore(mz, intensity, config)$mzgrid
    high <- mz > 2200
    alone <- run(weak)[high, ]
    both <- run(weak + tall)[high, ]
    expect_gt(max(alone), 0)
    ## The core sets values below 1e-6 of the largest one to 0, which is
    ## 1 % of the weak signal here.
    expect_lt(max(abs(both - alone)) / max(alone), 0.02)
})
