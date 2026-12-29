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
    r <- deconvoluteUniDec(.simSpectrum(), .simParam())
    r@results[[1L]]$fit <- NULL
    expect_error(validObject(r), "each element of 'results'")
})

test_that("deconvoluteUniDec() finds the mass of a simulated protein", {
    x <- .simSpectrum()
    r <- deconvoluteUniDec(x, .simParam())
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
    expect_identical(dim(unidecr:::.unpackGrid(res$mzgrid))[2L],
        length(res$charges))
    expect_identical(r@param, .simParam())
    expect_identical(r@provenance$unidecr,
        as.character(packageVersion("unidecr")))
    expect_output(show(r), "Peaks: 1")
})

test_that("matrix, data.frame and Spectra input give the same result", {
    x <- .simSpectrum()
    p <- .simParam()
    a <- deconvoluteUniDec(x, p)
    b <- deconvoluteUniDec(as.data.frame(x), p)
    ## Extra columns are dropped; mz and intensity are found by name.
    d <- data.frame(intensity = x[, "intensity"], rt = 1, mz = x[, "mz"])
    c <- deconvoluteUniDec(d, p)
    s <- deconvoluteUniDec(spectra(a), p)
    expect_identical(a@results, b@results)
    expect_identical(a@results, c@results)
    expect_identical(a@results, s@results)
    expect_error(deconvoluteUniDec(x[, 1, drop = FALSE], p), "two columns")
})

test_that("deconvoluteUniDec() handles several spectra and subsetting", {
    sp <- .simSpectra()
    r <- deconvoluteUniDec(sp, .simParam(),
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
    expect_identical(length(deconvoluteUniDec(sp[integer()], .simParam())), 0L)
})

test_that("errors name the spectrum", {
    sp <- .simSpectra()
    expect_error(deconvoluteUniDec(sp, .simParam(mzRange = c(5000, 6000))),
        "spectrum 1: no data points")
    expect_error(deconvoluteUniDec(.simSpectrum(), .simParam(),
        keepGrids = NA),
        "'keepGrids'")
})

test_that("keepGrids = FALSE drops the grids only", {
    x <- .simSpectrum()
    a <- deconvoluteUniDec(x, .simParam())
    b <- deconvoluteUniDec(x, .simParam(), keepGrids = FALSE)
    expect_identical(dim(b@results[[1L]]$mzgrid), c(0L, 0L))
    expect_identical(dim(b@results[[1L]]$massgrid), c(0L, 0L))
    keep <- setdiff(names(a@results[[1L]]), c("mzgrid", "massgrid"))
    expect_identical(a@results[[1L]][keep], b@results[[1L]][keep])
})

test_that("cores gives the same result and restores the threads", {
    x <- .simSpectrum()
    a <- deconvoluteUniDec(x, .simParam())
    expect_identical(a@provenance[c("workers", "threads")],
        list(workers = 1L, threads = 1L))
    old <- unidecr:::.ompSetThreads(3L)
    on.exit(unidecr:::.ompSetThreads(old))
    b <- deconvoluteUniDec(x, .simParam(), cores = 2L)
    ## Without OpenMP (Apple's default compiler) both are always 1.
    omp <- unidecr:::.ompAvailable()
    expect_identical(b@provenance$threads, if (omp) 2L else 1L)
    expect_identical(unidecr:::.ompSetThreads(3L), if (omp) 3L else 1L)
    expect_equal(b@results[[1L]]$peaks$mass, a@results[[1L]]$peaks$mass)
    expect_equal(b@results[[1L]]$mass, a@results[[1L]]$mass,
        tolerance = 1e-5)
    expect_identical(b@results[[1L]]$iterations,
        a@results[[1L]]$iterations)
    expect_type(unidecr:::.ompAvailable(), "logical")
    expect_error(deconvoluteUniDec(x, .simParam(), cores = 0),
        "'cores' must be a positive whole number")
    expect_error(deconvoluteUniDec(x, .simParam(), cores = 1.5), "'cores'")
    expect_error(deconvoluteUniDec(x, .simParam(), cores = NA), "'cores'")
    expect_error(deconvoluteUniDec(x, .simParam(), BPPARAM = 2L), "'BPPARAM'")
    expect_error(unidecr:::.ompSetThreads(0L), "positive")
})

test_that(".splitWorkers follows the documented rule", {
    sw <- function(n, p, openmp = TRUE, windows = FALSE)
        unname(unidecr:::.splitWorkers(n, p, openmp, windows))
    expect_identical(sw(10L, 1L), c(1L, 1L))
    expect_identical(sw(1L, 8L), c(1L, 8L))
    expect_identical(sw(3L, 8L), c(1L, 8L))
    expect_identical(sw(4L, 8L), c(4L, 2L))
    expect_identical(sw(7L, 8L), c(4L, 2L))
    expect_identical(sw(8L, 8L), c(8L, 1L))
    expect_identical(sw(122L, 8L), c(8L, 1L))
    expect_identical(sw(2L, 3L), c(1L, 3L))
    expect_identical(sw(2L, 2L), c(2L, 1L))
    ## Windows: threads for fewer than eight spectra per core.
    win <- function(n, p, ...) sw(n, p, ..., windows = TRUE)
    expect_identical(win(100L, 1L), c(1L, 1L))
    expect_identical(win(1L, 8L), c(1L, 8L))
    expect_identical(win(8L, 8L), c(1L, 8L))
    expect_identical(win(63L, 8L), c(1L, 8L))
    expect_identical(win(64L, 8L), c(8L, 1L))
    expect_identical(win(32L, 4L), c(4L, 1L))
    expect_identical(win(3L, 8L, FALSE), c(3L, 1L))
    ## Without OpenMP: one worker per spectrum, up to `cores`.
    expect_identical(sw(10L, 1L, FALSE), c(1L, 1L))
    expect_identical(sw(0L, 8L, FALSE), c(1L, 1L))
    expect_identical(sw(1L, 8L, FALSE), c(1L, 1L))
    expect_identical(sw(3L, 8L, FALSE), c(3L, 1L))
    expect_identical(sw(5L, 8L, FALSE), c(5L, 1L))
    expect_identical(sw(8L, 8L, FALSE), c(8L, 1L))
    expect_identical(sw(122L, 8L, FALSE), c(8L, 1L))
})

test_that(".splitCores builds the backend or uses the given one", {
    ## At most two workers: R CMD check limits BiocParallel to two cores.
    sc <- function(..., openmp = TRUE)
        unidecr:::.splitCores(..., openmp = openmp)
    s <- sc(1L, 4L)
    expect_s4_class(s$BPPARAM, "SerialParam")
    expect_identical(c(s$workers, s$threads), c(1L, 4L))
    s <- sc(16L, 2L)
    expect_identical(BiocParallel::bpnworkers(s$BPPARAM), 2L)
    expect_identical(c(s$workers, s$threads), c(2L, 1L))
    s <- sc(10L, 4L, BiocParallel::SnowParam(2L))
    expect_identical(c(s$workers, s$threads), c(2L, 2L))
    s <- sc(10L, 4L, BiocParallel::SerialParam())
    expect_identical(c(s$workers, s$threads), c(1L, 4L))
    s <- sc(10L, 1L, BiocParallel::SnowParam(2L))
    expect_identical(s$threads, 1L)
    s <- sc(2L, 8L, openmp = FALSE)
    expect_identical(BiocParallel::bpnworkers(s$BPPARAM), 2L)
    expect_identical(c(s$workers, s$threads), c(2L, 1L))
    s <- sc(10L, 4L, BiocParallel::SnowParam(2L), openmp = FALSE)
    expect_identical(c(s$workers, s$threads), c(2L, 1L))
})

test_that("workers give the same result with and without OpenMP", {
    ## Eight spectra per core, so that Windows uses workers, too.
    x <- .simSpectra(rep(c(20000, 18000), 8L))
    a <- deconvoluteUniDec(x, .simParam())
    b <- deconvoluteUniDec(x, .simParam(), cores = 2L)
    expect_identical(b@provenance[c("workers", "threads")],
        list(workers = 2L, threads = 1L))
    expect_identical(b@results, a@results)
})

test_that("method settings of UniDecParam are used", {
    x <- .simSpectrum()
    x[, "intensity"] <- x[, "intensity"] + 0.05
    base <- deconvoluteUniDec(x, .simParam())@results[[1L]]
    sm <- deconvoluteUniDec(x, .simParam(smoothWidth = 2,
        smoothMethod = "MovingAverage"))@results[[1L]]
    ref <- unidecr:::.smoothIntensity(
        unidecr:::.cropMz(x, min(x[, "mz"]), max(x[, "mz"])),
        method = "MovingAverage", halfWindowSize = 2L)
    expect_false(identical(sm$processed, base$processed))
    expect_equal(sm$processed[, "intensity"],
        ref[, "intensity"] / max(ref[, "intensity"]))
    bg <- deconvoluteUniDec(x, .simParam(backgroundWidth = 20,
        backgroundMethod = "SNIP"))@results[[1L]]
    expect_lt(min(bg$processed[, "intensity"]), 0.01)
    for (m in c("TopHat", "median", "ConvexHull"))
        expect_s4_class(deconvoluteUniDec(x, .simParam(backgroundWidth = 20,
            backgroundMethod = m)), "UniDecResult")
    lm <- deconvoluteUniDec(x, .simParam(peakMethod = "localMaxima",
        snr = 3))@results[[1L]]
    expect_equal(lm$peaks$mass[which.max(lm$peaks$height)], 20000,
        tolerance = 1e-3)
})

test_that("deconvoluteUniDec() reproduces the parity pipeline on all refs", {
    for (s in .paritySpectra()) {
        ref <- .readParityRef(s)
        exp <- unidecr:::.runUniDec(as.matrix(ref$raw), ref$config)
        obs <- deconvoluteUniDec(ref$raw, readUniDecConfig(ref$config))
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

test_that("accessors work on an empty result", {
    r <- UniDecResult()
    expect_identical(uniScore(r), numeric())
    expect_identical(rSquared(r), numeric())
    expect_s4_class(param(r), "UniDecParam")
    for (f in list(processedSpectra, fitted, massSpectra))
        expect_identical(length(f(r)), 0L)
    expect_identical(length(massSpectra(r, type = "peaks")), 0L)
    mp <- massPeaks(r)
    expect_s4_class(mp, "DataFrame")
    expect_identical(nrow(mp), 0L)
    expect_identical(colnames(mp), c("spectrumIndex",
        names(unidecr:::.PEAK_COLUMNS)))
})

test_that("accessors return the stored results", {
    sp <- .simSpectra()
    p <- .simParam()
    r <- deconvoluteUniDec(sp, p)
    res <- r@results
    expect_identical(param(r), p)
    expect_identical(uniScore(r), c(res[[1L]]$uniscore, res[[2L]]$uniscore))
    expect_identical(rSquared(r), c(res[[1L]]$rsquared, res[[2L]]$rsquared))

    ps <- processedSpectra(r)
    expect_s4_class(ps, "Spectra")
    expect_identical(length(ps), 2L)
    expect_identical(ps$rtime, c(10, 20))
    expect_identical(ps$centroided, c(FALSE, FALSE))
    expect_identical(Spectra::mz(ps)[[2L]],
        unname(res[[2L]]$processed[, "mz"]))
    expect_identical(Spectra::intensity(ps)[[2L]],
        unname(res[[2L]]$processed[, "intensity"]))

    ft <- fitted(r)
    expect_identical(Spectra::mz(ft)[[1L]], unname(res[[1L]]$processed[,
        "mz"]))
    expect_identical(Spectra::intensity(ft)[[1L]], res[[1L]]$fit)

    ms <- massSpectra(r)
    expect_identical(Spectra::mz(ms)[[1L]], unname(res[[1L]]$mass[, "mass"]))
    expect_identical(Spectra::intensity(ms)[[2L]],
        unname(res[[2L]]$mass[, "intensity"]))
    expect_identical(ms$uniScore, uniScore(r))
    expect_identical(ms$rSquared, rSquared(r))
    expect_identical(ms$rtime, c(10, 20))
    ## The input spectra are untouched.
    expect_identical(spectra(r), sp)

    mp <- massPeaks(r)
    expect_identical(mp$spectrumIndex, rep(1:2, vapply(res, function(x)
        nrow(x$peaks), integer(1))))
    expect_identical(mp$mass, c(res[[1L]]$peaks$mass, res[[2L]]$peaks$mass))
    expect_identical(mp$dScore, c(res[[1L]]$peaks$dscore,
        res[[2L]]$peaks$dscore))
    expect_identical(mp$csScore, c(res[[1L]]$peaks$cs_score,
        res[[2L]]$peaks$cs_score))
    expect_identical(mp$fwhm, c(res[[1L]]$peaks$errorFWHM,
        res[[2L]]$peaks$errorFWHM))

    pk <- massSpectra(r, type = "peaks")
    expect_identical(pk$centroided, c(TRUE, TRUE))
    expect_true(all(unidecr:::.PEAK_SCORE_VARIABLES %in%
        Spectra::peaksVariables(pk)))
    pd <- Spectra::peaksData(pk, columns = Spectra::peaksVariables(pk))
    expect_identical(pd[[1L]]$mz, sort(res[[1L]]$peaks$mass))
    expect_identical(pd[[1L]]$dScore,
        res[[1L]]$peaks$dscore[order(res[[1L]]$peaks$mass)])

    ## Subsetting keeps accessors in step.
    expect_identical(uniScore(r[2L]), uniScore(r)[2L])
    expect_identical(massPeaks(r[2L])$mass, res[[2L]]$peaks$mass)
})

test_that("accessors handle a spectrum without peaks", {
    ## When nothing is found, the peak picking returns only mass and
    ## height.
    r <- deconvoluteUniDec(.simSpectrum(), .simParam())
    r@results[[1L]]$peaks <- data.frame(mass = numeric(), height = numeric())
    mp <- massPeaks(r)
    expect_identical(nrow(mp), 0L)
    expect_identical(ncol(mp), 17L)
    pk <- massSpectra(r, type = "peaks")
    expect_identical(length(pk), 1L)
    expect_identical(lengths(pk), 0L)
})

test_that("pickPeaks() picks and scores peaks again", {
    sp <- .simSpectra()
    p <- .simParam()
    r <- deconvoluteUniDec(sp, p)
    ## Same settings: same peaks and scores.
    expect_identical(pickPeaks(r)@results, r@results)
    expect_identical(pickPeaks(r, p)@results, r@results)
    ## New peak settings: as if deconvoluteUniDec() had used them.
    for (p2 in list(.simParam(peakThreshold = 0.01, peakWindow = 200),
        .simParam(peakMethod = "localMaxima", snr = 3))) {
        a <- pickPeaks(r, p2)
        b <- deconvoluteUniDec(sp, p2)
        expect_identical(a@results, b@results)
        expect_identical(param(a), p2)
    }
    expect_error(pickPeaks(r, .simParam(peakWidth = 1)),
        "only the peak settings.*peakWidth")
    expect_error(pickPeaks(r, list()), "UniDecParam")
    g <- deconvoluteUniDec(sp[1L], p, keepGrids = FALSE)
    expect_error(pickPeaks(g), "spectrum 1: the charge state grids")
    expect_identical(length(pickPeaks(UniDecResult())), 0L)
})

test_that("deconvoluteUniDec() checks the class of its inputs", {
    x <- .simSpectrum()
    p <- .simParam()
    expect_error(deconvoluteUniDec(1:10, p), "'object' must be a Spectra")
    expect_error(deconvoluteUniDec(list(x), p), "'object' must be a Spectra")
    expect_error(deconvoluteUniDec(x, list()), "'param' must be a UniDecParam")
    expect_error(deconvoluteUniDec(x, p, threads = 2), "unused argument")
    ## A matrix, a data frame and a Spectra give the same result.
    a <- massPeaks(deconvoluteUniDec(x, p))
    expect_equal(massPeaks(deconvoluteUniDec(as.data.frame(x), p)), a)
    expect_equal(massPeaks(deconvoluteUniDec(.simSpectra()[1L], p)), a)
})
