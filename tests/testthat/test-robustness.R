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

## Four spectra: the second is empty, the fourth has a missing value.
.partlyBad <- function() {
    good <- .simSpectra()
    sd <- S4Vectors::DataFrame(msLevel = c(1L, 1L), rtime = c(30, 40))
    sd$mz <- list(numeric(), c(1000, 1001, 1002))
    sd$intensity <- list(numeric(), c(1, NA, 1))
    c(good, Spectra::Spectra(sd))[c(1L, 3L, 2L, 4L)]
}

test_that("a bad spectrum does not stop the others", {
    sp <- .partlyBad()
    w <- capture_warnings(r <- deconvoluteUniDec(sp, .simParam()))
    expect_length(w, 1L)
    expect_match(w, "^2 of 4 spectra .*First: spectrum 2: no data points")
    expect_identical(is.na(failures(r)), c(TRUE, FALSE, TRUE, FALSE))
    expect_match(failures(r)[4L], "missing or infinite")
    good <- deconvoluteUniDec(sp[c(1L, 3L)], .simParam())
    expect_identical(r@results[c(1L, 3L)], good@results)
    expect_identical(failures(good), rep(NA_character_, 2L))
    ## Workers give the same result.
    expect_warning(p <- deconvoluteUniDec(sp, .simParam(),
        BPPARAM = BiocParallel::SnowParam(2L)), "2 of 4 spectra")
    expect_identical(p@results, r@results)
})

test_that("the accessors keep the place of a failed spectrum", {
    r <- suppressWarnings(deconvoluteUniDec(.partlyBad(), .simParam()))
    bad <- c(2L, 4L)
    expect_identical(length(r), 4L)
    expect_identical(which(is.na(uniScore(r))), bad)
    expect_identical(which(is.na(rSquared(r))), bad)
    expect_identical(unique(massPeaks(r)$spectrumIndex), c(1L, 3L))
    for (s in list(processedSpectra(r), fitted(r), massSpectra(r),
        massSpectra(r, type = "peaks"))) {
        expect_identical(s$rtime, c(10, 30, 20, 40))
        expect_identical(which(lengths(s) == 0L), bad)
    }
    expect_output(show(r), "UniScore: [0-9.]+.*Failed: 2")
    expect_output(show(r[2L]), "Peaks: 0.*Failed: 1")
    again <- pickPeaks(r, .simParam(peakThreshold = 0.5))
    expect_identical(failures(again), failures(r))
    m <- matchSpecies(r, data.frame(name = "A", mass = 20000), 20)
    expect_identical(unique(massPeaks(m)$spectrumIndex), c(1L, 3L))
    expect_false("species" %in% names(massPeaks(pickPeaks(m))))
    expect_identical(unique(matchShifts(r, data.frame(name = "B",
        mass = 10), 5, relativeTo = "all")$spectrumIndex), integer())
})

test_that("quantify() gives NA for a failed spectrum", {
    r <- suppressWarnings(deconvoluteUniDec(.partlyBad(), .simParam()))
    good <- r[is.na(failures(r))]
    for (n in c("sampleMax", "sampleSum", "peakMax", "peakSum", "none")) {
        se <- quantify(r, normalize = n)
        ref <- quantify(good, normalize = n)
        for (a in c("height", "area")) {
            v <- SummarizedExperiment::assay(se, a)
            expect_true(all(is.na(v[, c(2L, 4L)])))
            expect_identical(unname(v[, c(1L, 3L)]),
                unname(SummarizedExperiment::assay(ref, a)))
        }
        expect_identical(SummarizedExperiment::rowData(se),
            SummarizedExperiment::rowData(ref))
    }
})

test_that("plots leave out or refuse a failed spectrum", {
    r <- suppressWarnings(deconvoluteUniDec(.partlyBad(), .simParam()))
    for (f in list(plotUniDec, plotFit, plotMassSpectrum,
        plotChargeStates, plotChargeLadder))
        expect_error(f(r, 2L), "failed \\(no data points\\)")
    expect_silent(ggplot2::ggplot_build(plotMassPeaks(r)))
    for (type in c("mass", "mz")) {
        ## Every spectrum has a label, also a failed one at either end.
        b <- ggplot2::ggplot_build(plotStacked(r[c(2, 1, 4)], type = type))
        y <- b$layout$panel_params[[1L]]$y
        expect_identical(sum(!is.na(y$get_labels())), 3L)
        ## The only line is the one of the middle spectrum.
        expect_identical(floor(range(b$data[[1L]]$y)), c(1, 1))
        expect_silent(ggplot2::ggplot_build(plotStacked(r[2L],
            type = type)))
    }
})

test_that("a set in which every spectrum fails is an error", {
    sp <- .partlyBad()[c(2L, 4L)]
    expect_error(deconvoluteUniDec(sp, .simParam()),
        "^spectrum 1: no data points$")
})

test_that("an error in a queued processing step fails one spectrum", {
    sp <- Spectra::addProcessing(c(.simSpectra(), .simSpectra()[1L]),
        function(x, rtime, ...) {
            if (rtime > 15)
                stop("bad scan")
            x
        }, spectraVariables = "rtime")
    expect_warning(r <- deconvoluteUniDec(sp, .simParam()), "1 of 3")
    expect_identical(is.na(failures(r)), c(TRUE, FALSE, TRUE))
    expect_match(failures(r)[2L], "bad scan")
})

test_that("spectra marked as centroided give a warning", {
    sp <- .simSpectra()
    expect_no_warning(a <- deconvoluteUniDec(sp, .simParam()))
    sp$centroided <- c(NA, TRUE)
    expect_warning(b <- deconvoluteUniDec(sp, .simParam()),
        "1 of 2 spectra are marked as centroided \\(first: 2\\)")
    expect_identical(b@results, a@results)
    expect_warning(suggestPeakWidth(sp, .simParam()), "centroided")
    sp$centroided <- FALSE
    expect_no_warning(deconvoluteUniDec(sp, .simParam()))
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
