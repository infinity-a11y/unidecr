.ladderResult <- function(...) {
    x <- .simSpectrum(20000)
    x[, "intensity"] <- x[, "intensity"] +
        0.6 * .simSpectrum(20800)[, "intensity"]
    ## UniDec also finds half the mass, at 10 % of the height: the
    ## even charge states of 20800 Da fit it too.
    deconvoluteUniDec(x, .simParam(peakThreshold = 0.2), ...)
}

.layerData <- function(p, geom) {
    b <- ggplot2::ggplot_build(p)
    is <- vapply(p$layers, function(l) inherits(l$geom, geom), logical(1))
    b$data[is]
}

test_that("plotChargeLadder() marks the simulated charge states", {
    r <- .ladderResult()
    expect_equal(massPeaks(r)$mass, c(20000, 20800), tolerance = 1e-3)
    p <- plotChargeLadder(r, style = "spectrum")
    pt <- .layerData(p, "GeomPoint")[[1L]]
    for (m in massPeaks(r)$mass) {
        ## UniDec may drop the outermost charge states.
        at <- (m + 11:19 * 1.007276467) / 11:19
        near <- vapply(at, function(x) min(abs(pt$x - x)), numeric(1))
        expect_lt(max(near), 1e-6)
    }
    expect_true(nrow(pt) >= 18L && nrow(pt) <= 22L)
    expect_identical(length(unique(pt$colour)), 2L)
    expect_identical(length(unique(pt$shape)), 2L)
    ## The symbols sit on the spectrum.
    s <- r@results[[1L]]$processed
    expect_true(all(pt$y %in% s[, "intensity"]))
    k <- vapply(pt$x, function(x) which.min(abs(s[, "mz"] - x)),
        integer(1))
    expect_equal(pt$y, unname(s[k, "intensity"]))
    expect_setequal(.layerData(p, "GeomText")[[1L]]$label,
        paste0(10:20, "+"))
})

test_that("plotChargeLadder() takes peaks, labels and a threshold", {
    r <- .ladderResult()
    lab <- function(p) trimws(.layerData(p, "GeomText")[[2L]]$label)
    expect_identical(lab(plotChargeLadder(r)), c("20,000 Da", "20,800 Da"))
    expect_identical(lab(plotChargeLadder(r, labels = c(NA, "P + L"))),
        c("20,000 Da", "P + L"))
    expect_identical(lab(plotChargeLadder(r, peaks = 2,
        labels = c("P", "P + L"))), "P + L")
    ## Species of the same name stay apart.
    expect_identical(length(lab(plotChargeLadder(r,
        labels = c("P", "P")))), 2L)
    n <- function(t) nrow(.layerData(plotChargeLadder(r, style =
        "spectrum", threshold = t), "GeomPoint")[[1L]])
    expect_identical(n(1), 2L)
    expect_true(n(0) >= n(0.1))
    expect_error(plotChargeLadder(r, peaks = 3), "between 1 and 2")
    expect_error(plotChargeLadder(r, peaks = c(1, 1)), "different")
    expect_error(plotChargeLadder(r, labels = "P"), "each of the 2")
    expect_error(plotChargeLadder(r, threshold = 2), "from 0 to 1")
    expect_error(plotChargeLadder(.ladderResult(keepGrids = FALSE)),
        "grids were not kept")
})

test_that("ladders handle no peaks, many peaks and negative ions", {
    r <- .ladderResult()
    pk <- r@results[[1L]]$peaks
    none <- r
    none@results[[1L]]$peaks <- pk[0L, ]
    expect_silent(ggplot2::ggplot_build(plotChargeLadder(none)))
    many <- r
    many@results[[1L]]$peaks <- pk[rep(1:2, 4L), ]
    expect_message(p <- plotChargeLadder(many), "6 highest of 8")
    expect_silent(ggplot2::ggplot_build(p))
    res <- r@results[[1L]]
    ld <- unidecr:::.ladderData(res, 1L, unidecr:::.ladderPeaks(res),
        -1.007276467, 0)
    expect_true(all(grepl("^[0-9]+-$", ld$chargeLabel)))
})

test_that("ladders of the reference spectra explain their peaks", {
    ref <- .readParityRef("groel")
    r <- deconvoluteUniDec(ref$raw, readUniDecConfig(ref$config))
    d <- .layerData(plotChargeLadder(r, style = "spectrum"),
        "GeomPoint")[[1L]]
    ## 801 kDa GroEL; its strongest charge state is the base peak.
    expect_equal(max(d$y), 1, tolerance = 0.02)
    expect_true(all(abs(d$x * round(801000 / d$x) - 801000) < 300))
})

test_that("plotStacked() draws one line per spectrum, first on top", {
    sp <- .simSpectra(c(20000, 18000))
    sp$sample <- c("apo", "bound")
    r <- deconvoluteUniDec(sp, .simParam())
    for (type in c("mass", "mz")) {
        p <- plotStacked(r, type = type, labels = "sample")
        b <- ggplot2::ggplot_build(p)
        d <- b$data[[1L]]
        top <- tapply(d$y, d$group, max)
        expect_equal(as.vector(top), c(1.9, 0.9))
        y <- b$layout$panel_params[[1L]]$y
        expect_identical(y$get_labels(), c("apo", "bound"))
        expect_equal(as.numeric(y$get_breaks()), c(1, 0))
    }
    d <- ggplot2::ggplot_build(plotStacked(r))$data[[1L]]
    at <- vapply(split(d, d$group), function(s) s$x[which.max(s$y)],
        numeric(1))
    expect_equal(unname(at), c(20000, 18000), tolerance = 1e-3)
    ## Both lines span the same range.
    expect_equal(range(d$x[d$group == 1]), range(d$x[d$group == 2]))
    expect_s3_class(plotStacked(r, labels = c("a", "b")), "ggplot")
})

test_that("plotStacked() can keep the intensities between spectra", {
    x <- .simSpectrum()
    sd <- S4Vectors::DataFrame(msLevel = c(1L, 1L))
    sd$mz <- list(x[, "mz"], x[, "mz"])
    sd$intensity <- list(x[, "intensity"], x[, "intensity"] / 2)
    r <- deconvoluteUniDec(Spectra::Spectra(sd),
        .simParam(normalizeData = FALSE))
    d <- ggplot2::ggplot_build(plotStacked(r, type = "mz",
        normalize = FALSE))$data[[1L]]
    expect_equal(as.vector(tapply(d$y, d$group, max)), c(1.9, 0.45),
        tolerance = 1e-6)
})

test_that("a blank does not widen the axis of plotStacked()", {
    sp <- .simSpectra(c(20000, 18000))
    blank <- .simSpectra(20000)
    blank$intensity <- list(numeric(length(blank$mz[[1L]])))
    a <- deconvoluteUniDec(sp, .simParam())
    expect_warning(b <- deconvoluteUniDec(c(sp, blank), .simParam()),
        "no masses")
    for (type in c("mass", "mz")) {
        x <- function(r) range(plotStacked(r, type = type)$data$x)
        expect_equal(x(b), x(a))
    }
    expect_silent(ggplot2::ggplot_build(plotStacked(b[3L])))
})

test_that("plotStacked() checks its input", {
    r <- deconvoluteUniDec(.simSpectra(), .simParam())
    expect_error(plotStacked(list()), "UniDecResult")
    expect_error(plotStacked(r, labels = "sample"), "spectra variable")
    expect_error(plotStacked(r, labels = c("a", "b", "c")), "one label")
    expect_error(plotStacked(r, normalize = NA), "TRUE or FALSE")
    expect_silent(ggplot2::ggplot_build(plotStacked(UniDecResult())))
})
