## A simulated spectrum: a protein of `mass` Da with charges 10 to 20.
.simSpectrum <- function(mass = 20000, from = 900, to = 2200) {
    mz <- seq(from, to, by = 0.5)
    centres <- (mass + 10:20 * 1.007276467) / 10:20
    int <- rowSums(vapply(centres, function(m)
        exp(-(mz - m)^2 / (2 * 1.5^2)), numeric(length(mz))))
    cbind(mz = mz, intensity = int)
}
.simParam <- function(...)
    UniDecParam(chargeRange = c(5, 30), massRange = c(10000, 30000), ...)

.simSpectra <- function(masses = c(20000, 18000)) {
    sd <- S4Vectors::DataFrame(msLevel = rep(1L, length(masses)))
    pk <- lapply(masses, .simSpectrum)
    sd$mz <- lapply(pk, function(p) p[, "mz"])
    sd$intensity <- lapply(pk, function(p) p[, "intensity"])
    Spectra::Spectra(sd)
}

test_that("UniDecResult() returns a valid empty object", {
    r <- UniDecResult()
    expect_true(validObject(r))
    expect_identical(length(r), 0L)
    expect_s4_class(spectra(r), "Spectra")
    expect_output(show(r), "UniDecResult with 0 spectra")
    expect_identical(length(r[integer()]), 0L)
})

test_that("validity checks one result per spectrum", {
    r <- UniDecResult()
    r@results <- list(list())
    expect_error(validObject(r), "one element per spectrum")
    r <- deconvolute(.simSpectrum(), .simParam())
    r@results[[1L]]$fit <- NULL
    expect_error(validObject(r), "each element of 'results'")
})

test_that("deconvolute() finds the mass of a simulated protein", {
    x <- .simSpectrum()
    r <- deconvolute(x, .simParam())
    expect_s4_class(r, "UniDecResult")
    expect_true(validObject(r))
    expect_identical(length(r), 1L)
    res <- r@results[[1L]]
    expect_true(all(unidecr:::.RESULT_ELEMENTS %in% names(res)))
    expect_identical(nrow(res$peaks), 1L)
    expect_equal(res$peaks$mass, 20000, tolerance = 1e-3)
    expect_gt(res$uniscore, 0.5)
    expect_gt(res$rsquared, 0.9)
    expect_identical(colnames(res$mass), c("mass", "intensity"))
    expect_identical(length(res$fit), nrow(res$processed))
    expect_identical(ncol(res$mzgrid), length(res$charges))
    expect_identical(r@param, .simParam())
    expect_identical(r@provenance$unidecr,
        as.character(packageVersion("unidecr")))
    expect_identical(r@provenance$fftw, fftwVersion())
    expect_output(show(r), "Peaks: 1")
})

test_that("matrix, data.frame and Spectra input give the same result", {
    x <- .simSpectrum()
    p <- .simParam()
    a <- deconvolute(x, p)
    b <- deconvolute(as.data.frame(x), p)
    ## Extra columns are dropped; mz and intensity are found by name.
    d <- data.frame(intensity = x[, "intensity"], rt = 1, mz = x[, "mz"])
    c <- deconvolute(d, p)
    s <- deconvolute(spectra(a), p)
    expect_identical(a@results, b@results)
    expect_identical(a@results, c@results)
    expect_identical(a@results, s@results)
    expect_error(deconvolute(x[, 1, drop = FALSE], p), "two columns")
})

test_that("deconvolute() handles several spectra and subsetting", {
    sp <- .simSpectra()
    r <- deconvolute(sp, .simParam(),
        BPPARAM = BiocParallel::SerialParam())
    expect_identical(length(r), 2L)
    m <- vapply(r@results, function(x)
        x$peaks$mass[which.max(x$peaks$height)], numeric(1))
    expect_equal(m, c(20000, 18000), tolerance = 1e-3)
    expect_output(show(r), "per spectrum")
    r2 <- r[2L]
    expect_identical(length(r2), 1L)
    expect_identical(r2@results[[1L]], r@results[[2L]])
    expect_identical(length(r[c(TRUE, FALSE)]), 1L)
    expect_identical(r[], r)
    expect_error(r[3L], "out of bounds")
    expect_identical(length(deconvolute(sp[integer()], .simParam())), 0L)
})

test_that("errors name the spectrum", {
    sp <- .simSpectra()
    expect_error(deconvolute(sp, .simParam(mzRange = c(5000, 6000))),
        "spectrum 1: no data points")
    expect_error(deconvolute(.simSpectrum(), .simParam(), keepGrids = NA),
        "'keepGrids'")
})

test_that("keepGrids = FALSE drops the grids only", {
    x <- .simSpectrum()
    a <- deconvolute(x, .simParam())
    b <- deconvolute(x, .simParam(), keepGrids = FALSE)
    expect_identical(dim(b@results[[1L]]$mzgrid), c(0L, 0L))
    expect_identical(dim(b@results[[1L]]$massgrid), c(0L, 0L))
    keep <- setdiff(names(a@results[[1L]]), c("mzgrid", "massgrid"))
    expect_identical(a@results[[1L]][keep], b@results[[1L]][keep])
})

test_that("method settings of UniDecParam are used", {
    x <- .simSpectrum()
    x[, "intensity"] <- x[, "intensity"] + 0.05
    base <- deconvolute(x, .simParam())@results[[1L]]
    sm <- deconvolute(x, .simParam(smoothWidth = 2,
        smoothMethod = "MovingAverage"))@results[[1L]]
    ref <- unidecr:::.smoothIntensity(
        unidecr:::.cropMz(x, min(x[, "mz"]), max(x[, "mz"])),
        method = "MovingAverage", halfWindowSize = 2L)
    expect_false(identical(sm$processed, base$processed))
    expect_equal(sm$processed[, "intensity"],
        ref[, "intensity"] / max(ref[, "intensity"]))
    bg <- deconvolute(x, .simParam(backgroundWidth = 20,
        backgroundMethod = "SNIP"))@results[[1L]]
    expect_lt(min(bg$processed[, "intensity"]), 0.01)
    for (m in c("TopHat", "median", "ConvexHull"))
        expect_s4_class(deconvolute(x, .simParam(backgroundWidth = 20,
            backgroundMethod = m)), "UniDecResult")
    lm <- deconvolute(x, .simParam(peakMethod = "localMaxima",
        snr = 3))@results[[1L]]
    expect_equal(lm$peaks$mass[which.max(lm$peaks$height)], 20000,
        tolerance = 1e-3)
})

test_that("deconvolute() reproduces the parity pipeline on all refs", {
    for (s in .paritySpectra()) {
        ref <- .readParityRef(s)
        exp <- unidecr:::.runUniDec(as.matrix(ref$raw), ref$config)
        obs <- deconvolute(ref$raw, readUniDecConfig(ref$config))
        res <- obs@results[[1L]]
        expect_identical(unname(res$processed), unname(exp$processed),
            label = paste(s, "processed"))
        expect_identical(res$mass[, "mass"], exp$mass$mass,
            label = paste(s, "mass"))
        expect_identical(res$mass[, "intensity"], exp$mass$intensity,
            label = paste(s, "mass intensity"))
        expect_identical(res$fit, exp$fit, label = paste(s, "fit"))
        expect_identical(res$peaks, exp$peaks, label = paste(s, "peaks"))
        expect_identical(res$uniscore, exp$uniscore,
            label = paste(s, "UniScore"))
    }
})
