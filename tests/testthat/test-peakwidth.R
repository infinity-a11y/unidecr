## Peak width suggestion: parity with Python UniDec's auto_peak_width()
## on the example spectra (ref/peak_width.tsv, written by
## make_references.py --settings), then the checks unidecr adds.

.processedRef <- function(name) as.matrix(
    .readGz(.parityDir(name, "input_processed.txt.gz")))
.suggestRef <- function(name) suppressWarnings(suggestPeakWidth(
    .processedRef(name), UniDecParam(), preprocess = FALSE))

## Peaks of the given widths and shape on a fine axis.
.peaksOfWidth <- function(centres, widths, heights = 1, shape = 1L,
    step = 0.1) {
    mz <- seq(min(centres) - 100, max(centres) + 100, by = step)
    y <- rowSums(mapply(function(m, w, h) {
        p <- unidecr:::.fitShape(mz, c(w, m, 1, 0), shape)
        h * p / max(p)
    }, centres, widths, heights))
    cbind(mz = mz, intensity = y)
}

test_that("the peak fit matches Python UniDec", {
    ref <- utils::read.delim(.parityDir("peak_width.tsv"))
    expect_setequal(ref$spectrum, .paritySpectra())
    for (i in seq_len(nrow(ref))) {
        name <- ref$spectrum[i]
        r <- ref[i, ]
        x <- .processedRef(name)
        expect_identical(nrow(unidecr:::.isolatePeak(x)), r$points,
            label = name)
        fit <- unidecr:::.fitShapes(unidecr:::.isolatePeak(x))
        ## Never a worse fit than UniDec's, for any shape.
        sse <- c(r$sse0, r$sse1, r$sse2)
        expect_true(all(fit$sse <= sse * (1 + 1e-6)),
            label = name)
        ## UniDec's fit of ADH fails (a flat line at zero).
        if (name == "adh")
            next
        expect_equal(unidecr:::.autoPeakWidth(x), fit, label = name)
        expect_identical(fit$shape, unidecr:::.PEAK_SHAPES[r$psfun + 1L],
            label = name)
        ## GroEL HCD: UniDec stops short of the best fit.
        tol <- if (name == "groel_hcd") 0.006 else 1e-5
        expect_equal(fit$width, r$width, tolerance = tol, label = name)
    }
})

test_that("a suggestion is given only where it can be trusted", {
    for (name in c("groel", "bsa", "popc_nanodisc")) {
        s <- .suggestRef(name)
        expect_identical(s$status, "ok", label = name)
        expect_equal(s$peakWidth, s$medianWidth, tolerance = 0.15,
            label = name)
    }
    ## Found in the narrower window only. UniDec's settings file for this
    ## spectrum has the same shape and a width of 16.7.
    x <- .processedRef("adh")
    expect_lt(unidecr:::.fitShapes(unidecr:::.isolatePeak(x))$rsquared,
        0.9)
    s <- .suggestRef("adh")
    expect_identical(s$status, "ok")
    expect_identical(s$peakShape, "splitGaussianLorentzian")
    ## Python UniDec's isolated_peak_fit() in the narrower window.
    expect_equal(s$peakWidth, 21.0993, tolerance = 1e-4)
    s <- .suggestRef("groel_hcd")
    expect_identical(s$status, "widthsDiffer")
    expect_true(is.na(s$peakWidth))
    expect_gt(s$rSquared, 0.99)
    expect_gt(s$maxWidth, 20 * s$minWidth)
    expect_equal(s$medianWidth, 1.2, tolerance = 0.05)
})

test_that("known widths and shapes are found", {
    centres <- 2000 + 0:4 * 40
    for (k in 1:3) {
        x <- .peaksOfWidth(centres, rep(3, 5), c(.5, .8, 1, .8, .5), k)
        s <- suggestPeakWidth(x, UniDecParam())
        expect_identical(s$status, "ok", label = k)
        expect_identical(s$peakShape, unidecr:::.PEAK_SHAPES[k])
        expect_equal(s$peakWidth, 3, tolerance = 0.05, label = k)
        expect_equal(s$medianWidth, 3, tolerance = 0.05, label = k)
        expect_equal(s$mz, 2080, tolerance = 1e-4)
    }
})

test_that("problems give NA and a warning, not a width", {
    x <- .peaksOfWidth(2000 + 0:4 * 40, c(1, 1, 5, 5, 5),
        c(.5, .8, 1, .8, .5))
    expect_warning(s <- suggestPeakWidth(x, UniDecParam()),
        "very different widths")
    expect_identical(s$status, "widthsDiffer")
    expect_true(is.na(s$peakWidth))
    ## Passed on as it is, it stops instead of being used.
    expect_error(UniDecParam(peakWidth = s$peakWidth), "peakWidth")
    ## Too few points for a fit; nothing but zeros.
    few <- cbind(mz = 1:5, intensity = c(0, 1, 3, 1, 0))
    expect_warning(s <- suggestPeakWidth(few, UniDecParam()),
        "could not be fitted")
    expect_identical(s$status, "poorFit")
    expect_true(is.na(s$rSquared) && is.na(s$peakShape))
    ## Noise without peaks.
    set.seed(1)
    noise <- cbind(mz = 1:500, intensity = stats::runif(500))
    expect_warning(s <- suggestPeakWidth(noise, UniDecParam()))
    expect_true(is.na(s$peakWidth))
    zero <- cbind(mz = 1:50, intensity = rep(0, 50))
    expect_warning(s <- suggestPeakWidth(zero, UniDecParam()),
        "no peak was found")
    expect_identical(s$status, "noPeak")
    flat <- cbind(mz = 1:50, intensity = rep(1, 50))
    expect_warning(s <- suggestPeakWidth(flat, UniDecParam()))
    expect_true(is.na(s$peakWidth))
})

test_that("suggestPeakWidth() takes Spectra, matrix and data frame", {
    sp <- .simSpectra()
    p <- .simParam(mzRange = c(1000, 2100))
    s <- suggestPeakWidth(sp, p)
    expect_s4_class(s, "DataFrame")
    expect_identical(s$spectrumIndex, 1:2)
    expect_identical(s$status, c("ok", "ok"))
    ## The simulated peaks have a standard deviation of 1.5.
    expect_equal(s$peakWidth, rep(1.5 * 2.35482, 2), tolerance = 1e-3)
    one <- .simSpectrum()
    expect_identical(suggestPeakWidth(one, p)$peakWidth, s$peakWidth[1L])
    expect_identical(suggestPeakWidth(as.data.frame(one), p),
        suggestPeakWidth(one, p))
    expect_identical(nrow(suggestPeakWidth(sp[integer()], p)), 0L)
    ## The queue does the preprocessing, or suggestPeakWidth() does.
    pp <- preprocessUniDec(sp, p)
    expect_identical(suggestPeakWidth(pp, p, preprocess = FALSE), s)
    expect_warning(suggestPeakWidth(pp, p), "already have UniDec")
    expect_error(suggestPeakWidth(sp, p, preprocess = NA), "preprocess")
})

test_that("one warning covers all spectra with the same problem", {
    res <- data.frame(status = rep("poorFit", 7))
    expect_warning(unidecr:::.warnWidthStatus(res),
        "spectrum 1, 2, 3, 4, 5 and 2 more")
})

test_that(".fallsTo() finds the nearest point at or below a level", {
    f <- unidecr:::.fallsTo
    y <- c(0, 1, 5, 9, 5, 3, 1)
    expect_identical(f(y, 4L, 4.5, 1L), 6L)
    expect_identical(f(y, 4L, 4.5, -1L), 2L)
    expect_identical(f(y, 4L, 5, 1L), 5L)
    expect_identical(f(y, 4L, 0.5, 1L), NA_integer_)
    expect_identical(f(y, 7L, 0.5, 1L), NA_integer_)
    ## Further away than the first stretches.
    set.seed(1)
    y <- c(0, runif(999, 1, 2), 3, runif(499, 1, 2), 0.5)
    expect_identical(f(y, 1001L, 0.5, 1L), 1501L)
    expect_identical(f(y, 1001L, 0.5, -1L), 1L)
})
