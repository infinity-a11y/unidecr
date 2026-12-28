## Realistic edge cases of input, settings and session state.

test_that("the decimal mark of the session does not change results", {
    x <- .simSpectrum()
    a <- deconvoluteUniDec(x, .simParam())
    f <- tempfile(fileext = "_conf.dat")
    old <- options(OutDec = ",")
    on.exit({
        options(old)
        unlink(f)
    })
    b <- deconvoluteUniDec(x, .simParam())
    expect_identical(b@results, a@results)
    writeUniDecConfig(.simParam(), f)
    expect_identical(readUniDecConfig(f), .simParam())
    expect_silent(ggplot2::ggplot_build(plotMassSpectrum(a)))
})

test_that("forked workers can use threads after a threaded run", {
    skip_on_os("windows")
    skip_if_not(unidecr:::.ompAvailable())
    ## A new R process with a time limit: a regression would hang. It
    ## uses two workers, the most that R CMD check allows.
    code <- sprintf(paste("library(unidecr, lib.loc = %s);",
        "x <- cbind(mz = 900:2200 + 0, intensity = 1 + sin(1:1301));",
        "p <- UniDecParam(chargeRange = c(5, 30),",
        "massRange = c(1e4, 3e4), iterations = 3);",
        "s <- spectra(deconvoluteUniDec(x, p, cores = 4));",
        "r <- deconvoluteUniDec(c(s, s), p, cores = 4);",
        "cat('DONE', unlist(r@provenance[c('workers', 'threads')]))"),
        deparse(dirname(find.package("unidecr"))))
    f <- tempfile(fileext = ".R")
    on.exit(unlink(f))
    writeLines(code, f)
    out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
        shQuote(f), stdout = TRUE, stderr = TRUE, timeout = 120))
    expect_true(any(grepl("DONE 2 2", out, fixed = TRUE)),
        info = paste(out, collapse = "\n"))
})

test_that("spectra without data points stop the run at the start", {
    sp <- .simSpectra()
    sd <- S4Vectors::DataFrame(msLevel = 1L)
    sd$mz <- list(numeric())
    sd$intensity <- list(numeric())
    sp <- c(sp, Spectra::Spectra(sd))
    expect_error(deconvoluteUniDec(sp, .simParam()),
        "1 of 3 spectra have no data points \\(first: 3\\)")
    expect_identical(length(deconvoluteUniDec(Spectra::filterEmptySpectra(sp),
        .simParam())), 2L)
})

test_that("a spectrum too dense for the core is an error, not a crash", {
    ## 60,000 points that all lie within one very wide peak: more than
    ## 2^31 values, which wrap around in the core.
    x <- cbind(mz = seq(900, 2200, length.out = 60000), intensity = 1)
    expect_error(deconvoluteUniDec(x, .simParam(peakWidth = 1000)),
        "^spectrum 1: the data points are too dense .*'mzBinSize'")
    ## Fewer than 2^31 values, but more memory than allowed.
    expect_error(deconvoluteUniDec(x[seq_len(40000), ],
        .simParam(peakWidth = 1000)), "limit 4.3 GB")
    ## Merging points, as the message says, makes it work.
    expect_s4_class(deconvoluteUniDec(x, .simParam(peakWidth = 1000,
        mzBinSize = 100, iterations = 2)), "UniDecResult")
    core <- function(x, cfg)
        unidecr:::.runUniDecCore(x[, "mz"], x[, "intensity"], cfg)
    ## On a linear axis (linflag 0) the core keeps one peak shape only.
    cfg <- list(startz = 5, endz = 6, masslb = 5000, massub = 10000,
        mzsig = 1000, numit = 1, linflag = 0)
    x <- x[seq_len(40000), ]
    expect_type(core(x, cfg), "list")
    cfg$linflag <- 2
    expect_error(core(x, cfg), "too dense")
    ## A negative beta needs a second table: half the values are enough.
    x <- x[seq_len(25000), ]
    cfg$beta <- -1
    expect_error(core(x, cfg), "too dense")
})

test_that("a charge grid too large for the core is an error", {
    x <- cbind(mz = 900 + 1:60000 / 100, intensity = 1)
    expect_error(unidecr:::.runUniDecCore(x[, "mz"], x[, "intensity"],
        list(startz = 1, endz = 40000)),
        "too many data points and charge states")
})

test_that("a blank spectrum gives no peaks, a warning and no output", {
    x <- .simSpectrum()
    x[, "intensity"] <- 0
    expect_output(expect_warning(r <- deconvoluteUniDec(x, .simParam()),
        "spectrum 1: UniDec found no masses"), NA)
    expect_identical(nrow(massPeaks(r)), 0L)
    expect_identical(uniScore(r), 0)
    expect_output(show(r), "Peaks: 0")
    ## Workers report it too, with the position of the spectrum.
    s <- c(.simSpectra(), spectra(r))
    expect_warning(deconvoluteUniDec(s, .simParam(),
        BPPARAM = BiocParallel::SnowParam(2L)),
        "spectrum 3: UniDec found no masses")
    ## A noise-relative threshold has no noise level to use here.
    expect_no_warning(p <- unidecr:::.pickPeaks(cbind(1:5, 0),
        threshold = 3))
    expect_identical(nrow(p), 0L)
})

test_that("errors of a spectrum are raised without BiocParallel's text", {
    x <- .simSpectrum()
    expect_error(deconvoluteUniDec(x, UniDecParam(chargeRange = c(1, 3),
        massRange = c(1e5, 2e5))),
        "^spectrum 1: no data point fits a mass in 'massRange'")
    expect_error(deconvoluteUniDec(x, .simParam(mzRange = c(1000, 1000.2))),
        "^spectrum 1: fewer than two data points")
    expect_error(deconvoluteUniDec(x[nrow(x):1, ], .simParam()),
        "^m/z values must be in increasing order")
    expect_error(deconvoluteUniDec(.simSpectra(),
        .simParam(mzRange = c(5000, 6000)),
        BPPARAM = BiocParallel::SnowParam(2L)),
        "^spectrum 1: no data points between")
})

test_that("the core is silent, also for settings it comments on", {
    x <- .simSpectrum()
    expect_silent(deconvoluteUniDec(x, .simParam(mzBinSize = 0.5,
        linFlag = 0)))
    expect_silent(deconvoluteUniDec(x, .simParam(aggressive = 1)))
    n <- sink.number()
    expect_warning(deconvoluteUniDec(x, .simParam(suppressionTopX = 2)),
        "UniDec: Invalid value for zcutoff")
    expect_identical(sink.number(), n)
})

test_that("settings that cannot work are rejected at once", {
    expect_error(UniDecParam(massRange = c(5000, Inf)), "finite")
    expect_error(UniDecParam(peakWidth = Inf), "single finite value")
    expect_identical(UniDecParam(mzRange = c(600, Inf))@mzRange,
        c(600, Inf))
    expect_error(UniDecParam(rawFlag = 2), "0 or 1")
    expect_error(UniDecParam(variablePw = 1), "not supported")
    expect_error(UniDecParam(mzBinSize = 0.5), "number of data points")
    expect_s4_class(UniDecParam(mzBinSize = 0.5, linFlag = 0),
        "UniDecParam")
})

test_that("the moving minimum equals its definition", {
    set.seed(1)
    y <- rnorm(60)
    n <- length(y)
    for (b in c(1, 1.5, 2, 3, 7, 7.2, 20, 100)) {
        exp <- vapply(seq_len(n) - 1, function(i)
            min(y[(trunc(max(0, i - b)) + 1):trunc(min(i + b, n))]),
            numeric(1))
        expect_identical(unidecr:::.runningMinimum(y, b), exp,
            label = paste("b =", b))
    }
})

test_that("score helpers select the same points as comparisons", {
    m <- seq(10, 100, by = 10)
    for (w in list(c(20, 50), c(15, 55), c(0, 200), c(41, 42), c(-5, 0),
        c(200, 300))) {
        expect_identical(unidecr:::.indexRange(m, w),
            which(m >= w[1L] & m <= w[2L]))
        expect_identical(unidecr:::.indexRange(m, w, open = TRUE),
            which(m > w[1L] & m < w[2L]))
    }
    y <- c(5, 3, 4, 1, 9, 2, 8, 0, 7, 6)
    expect_identical(unidecr:::.runningDip(y, 5L, c(4L, 2L, 6L), -1L, 9),
        c(1, 1, 9))
    expect_identical(unidecr:::.runningDip(y, 5L, c(7L, 8L, 4L), 1L, 9),
        c(2, 0, 9))
    expect_identical(unidecr:::.runningDip(y, 5L, integer(), 1L, 9),
        numeric())
})

test_that("a misspelt or unknown argument is reported", {
    p <- .simParam()
    sp <- .simSpectra()
    expect_error(deconvoluteUniDec(sp, p, keepgrid = TRUE),
        "unused argument")
    res <- deconvoluteUniDec(sp, p)
    expect_warning(preprocessUniDec(sp, p, window = 1), "window")
    expect_warning(pickPeaks(res, peakThreshold = 0.5), "peakThreshold")
    expect_warning(suggestPeakWidth(sp, p, shape = 1), "shape")
    expect_warning(quantify(res, normalise = "none"), "normalise")
    x <- data.frame(name = "A", mass = 20000)
    expect_warning(matchSpecies(res, x, 10, candidates = "all"),
        "candidates")
    expect_warning(matchSpecies(20000, x, 10, PPM = 5), "PPM")
    expect_warning(matchShifts(res, x, 10, ppm = 5), "ppm")
    expect_warning(matchShifts(c(1, 2), x, 10, ppm = 5), "ppm")
})
