## Scans of a simulated protein on m/z axes that shift from scan to scan.
.simScans <- function(shift = c(0, 0.13, 0.31), mass = 20000,
    scale = rep(1, length(shift)), sample = "A") {
    pk <- lapply(seq_along(shift), function(i) {
        x <- .simSpectrum(mass, from = 900 + shift[i], to = 2200 + shift[i])
        x[, "intensity"] <- .simSignal(x[, "mz"], mass) * scale[i]
        x
    })
    .asSpectra(pk, rtime = seq_along(shift) * 10,
        sample = rep(sample, length(shift)))
}
.simSignal <- function(mz, mass = 20000) {
    centres <- (mass + 10:20 * 1.007276467) / 10:20
    rowSums(vapply(centres, function(m)
        exp(-(mz - m)^2 / (2 * 1.5^2)), numeric(length(mz))))
}
.asSpectra <- function(pk, ...) {
    sd <- S4Vectors::DataFrame(msLevel = rep(1L, length(pk)), ...)
    sd$mz <- lapply(pk, function(p) p[, 1L])
    sd$intensity <- lapply(pk, function(p) p[, 2L])
    Spectra::Spectra(sd)
}
.peaks <- function(x, i = 1L) Spectra::peaksData(x)[[i]]

test_that("combineScans() sums scans on different m/z axes", {
    sp <- .simScans(scale = c(1, 2, 3))
    expect_length(Reduce(intersect, as.list(Spectra::mz(sp))), 0L)
    res <- combineScans(sp, f = sp$sample)
    expect_s4_class(res, "Spectra")
    expect_length(res, 1L)
    x <- .peaks(res)
    ## Away from the ends, where not all scans have data.
    x <- x[x[, "mz"] > 901 & x[, "mz"] < 2199, ]
    expect_false(is.unsorted(x[, "mz"], strictly = TRUE))
    expect_equal(x[, "intensity"], 6 * .simSignal(x[, "mz"]),
        tolerance = 0.02, ignore_attr = TRUE)
})

test_that("the default axis has the resolution of the fullest scan", {
    fine <- cbind(seq(1000, 1100, by = 0.1), 1)
    coarse <- cbind(seq(990, 1110, by = 1), 1)
    sp <- .asSpectra(list(coarse, fine))
    x <- .peaks(combineScans(sp, f = c(1, 1)))
    r <- x[-1L, "mz"] / diff(x[, "mz"])
    expect_equal(range(r), rep(median(fine[-1L, 1L] / 0.1) + 1, 2),
        tolerance = 1e-3)
    expect_equal(x[1L, "mz"], 990, ignore_attr = TRUE)
    inner <- x[, "mz"] > 1000 & x[, "mz"] < 1100
    expect_equal(range(x[inner, "intensity"]), c(2, 2))
    expect_equal(range(x[!inner, "intensity"]), c(1, 1))
})

test_that("gaps in the fullest scan do not change the resolution", {
    mz <- c(seq(1000, 1010, by = 0.1), seq(1900, 1910, by = 0.1))
    sp <- .asSpectra(list(cbind(mz, 1), cbind(mz[1:50], 1)))
    x <- .peaks(combineScans(sp, f = c(1, 1)))
    expect_equal((x[-1L, "mz"] / diff(x[, "mz"]))[1L],
        median(mz[-1L] / diff(mz)) + 1, tolerance = 1e-6,
        ignore_attr = TRUE)
})

test_that("mzBinSize gives an even axis shared by all samples", {
    sp <- c(.simScans(), .simScans(c(0.2, 0.4), 18000, sample = "B"))
    res <- combineScans(sp, f = sp$sample, mzBinSize = 0.25)
    mzs <- Spectra::mz(res)
    expect_equal(mzs[[1L]] / 0.25, round(mzs[[1L]] / 0.25))
    expect_equal(range(diff(mzs[[1L]])), c(0.25, 0.25))
    expect_true(all(mzs[[2L]] %in% mzs[[1L]]))
    expect_error(combineScans(sp, f = sp$sample, mzBinSize = 5000),
        "mzBinSize")
})

test_that("zeros left out of some scans do not change the sum", {
    full <- .simSpectrum()
    full[full[, "intensity"] < 1e-6, "intensity"] <- 0
    zero <- full[, "intensity"] == 0
    n <- length(zero)
    ## Keep the zeros next to the signal, as vendor files do.
    keep <- !zero | !c(zero[-1L], TRUE) | !c(TRUE, zero[-n])
    expect_lt(sum(keep), n)
    sparse <- full[keep, ]
    a <- .asSpectra(list(full, full))
    b <- .asSpectra(list(full, sparse))
    expect_equal(.peaks(combineScans(a, f = c(1, 1))),
        .peaks(combineScans(b, f = c(1, 1))))
})

test_that("FUN = 'mean' divides by all scans of the sample", {
    pk <- list(.simSpectrum(), .simSpectrum()[0L, ], .simSpectrum())
    sp <- .asSpectra(pk)
    total <- .peaks(combineScans(sp, f = rep(1, 3)))
    avg <- .peaks(combineScans(sp, f = rep(1, 3), FUN = "mean"))
    expect_equal(avg[, "intensity"], total[, "intensity"] / 3)
    p <- .simParam()
    expect_equal(massPeaks(deconvoluteUniDec(total, p)),
        massPeaks(deconvoluteUniDec(avg, p)), tolerance = 1e-5)
})

test_that("samples keep their order and constant spectra variables", {
    sp <- c(.simScans(sample = "B"), .simScans(c(0, 0.2), 18000))
    sp$ligand <- rep(c(5, 0), c(3, 2))
    sp <- sp[c(1, 4, 2, 5, 3)]
    res <- combineScans(sp, f = sp$sample)
    expect_identical(res$sample, c("B", "A"))
    expect_identical(res$ligand, c(5, 0))
    expect_identical(res$msLevel, c(1L, 1L))
    expect_identical(res$rtime, c(NA_real_, NA_real_))
    lv <- factor(sp$sample, levels = c("A", "none", "B"))
    expect_identical(combineScans(sp, f = lv)$sample, c("A", "B"))
    ## A variable that varies in one sample only.
    sp$x <- c("u", "v", "u", "w", "u")
    expect_identical(combineScans(sp, f = sp$sample)$x, c("u", NA))
    sp$x <- S4Vectors::Rle(c(1, 2, 1, 3, 1))
    expect_identical(as.vector(combineScans(sp, f = sp$sample)$x),
        c(1, NA))
    ## List variables: kept if constant, dropped otherwise.
    sp$l <- rep(list(1:2), 5)
    expect_identical(as.list(combineScans(sp, f = sp$sample)$l),
        rep(list(1:2), 2))
    sp$l <- as.list(1:5)
    expect_false("l" %in% Spectra::spectraVariables(combineScans(sp,
        f = sp$sample)))
})

test_that("the data origin is the default sample", {
    sp <- c(.simScans(), .simScans(mass = 18000))
    expect_error(combineScans(sp), "data origin")
    Spectra::dataOrigin(sp) <- rep(c("a.mzML", "b.mzML"), each = 3)
    res <- combineScans(sp)
    expect_identical(Spectra::dataOrigin(res), c("a.mzML", "b.mzML"))
})

test_that("empty and one-point scans add nothing", {
    x <- .simSpectrum()
    one <- cbind(mz = 1500, intensity = 1e6)
    sp <- .asSpectra(list(x, x[0L, ], one, x))
    ref <- .asSpectra(list(x, x))
    expect_equal(.peaks(combineScans(sp, f = rep(1, 4))),
        .peaks(combineScans(ref, f = c(1, 1))))
    none <- .asSpectra(list(x[0L, ], x[0L, ]))
    expect_identical(lengths(combineScans(none, f = c(1, 1))), 0L)
    same <- .asSpectra(list(rbind(one, one), rbind(one, one)))
    expect_identical(lengths(combineScans(same, f = c(1, 1))), 0L)
})

test_that("missing intensities are an error that names the sample", {
    x <- .simSpectrum()
    x[10L, "intensity"] <- NA
    sp <- .asSpectra(list(.simSpectrum(), x))
    expect_error(combineScans(sp, f = c("A", "B")), "sample 'B'.*missing")
})

test_that("a sample with one scan keeps its data points", {
    sp <- .simScans(0.13)
    expect_equal(.peaks(combineScans(sp, f = sp$sample)), .peaks(sp))
    x <- .peaks(combineScans(sp, f = sp$sample, mzBinSize = 0.5))
    expect_equal(x[1:2, "mz"], c(900.5, 901), ignore_attr = TRUE)
})

test_that("combineScans() checks its input", {
    sp <- .simScans()
    expect_error(combineScans(.simSpectrum(), f = 1), "Spectra")
    expect_error(combineScans(sp, f = c("A", "B")), "one value per")
    expect_error(combineScans(sp, f = c("A", NA, "B")), "missing")
    expect_error(combineScans(sp, f = sp$sample, mzBinSize = -1),
        "mzBinSize")
    expect_error(combineScans(sp, f = sp$sample, mzBinSize = NA_real_),
        "mzBinSize")
    expect_error(combineScans(sp, f = sp$sample, FUN = "max"), "arg")
    ms2 <- sp
    ms2$msLevel <- c(1L, 1L, 2L)
    expect_error(combineScans(ms2, f = ms2$sample), "MS level")
    expect_length(combineScans(ms2, f = ms2$msLevel), 2L)
    pol <- sp
    pol$polarity <- c(1L, NA, 0L)
    expect_error(combineScans(pol, f = pol$sample), "polarity")
    pol$polarity <- c(1L, NA, 1L)
    expect_length(combineScans(pol, f = pol$sample), 1L)
    cent <- sp
    cent$centroided <- TRUE
    expect_warning(combineScans(cent, f = cent$sample), "centroided")
    pp <- preprocessUniDec(sp, .simParam())
    expect_warning(combineScans(pp, f = pp$sample), "preprocessUniDec")
    expect_length(combineScans(Spectra::Spectra()), 0L)
})

test_that("queued processing steps run on the scans", {
    sp <- .simScans()
    dbl <- Spectra::addProcessing(sp, function(x, ...) {
        x[, 2L] <- 2 * x[, 2L]
        x
    })
    expect_equal(.peaks(combineScans(dbl, f = dbl$sample))[, 2L],
        2 * .peaks(combineScans(sp, f = sp$sample))[, 2L])
})

test_that("deconvoluteUniDec() takes the combined spectra", {
    sp <- c(.simScans(), .simScans(c(0.2, 0.4), 18000, sample = "B"))
    res <- deconvoluteUniDec(combineScans(sp, f = sp$sample), .simParam())
    pk <- massPeaks(res, spectraVariables = "sample")
    top <- pk[pk$height == ave(pk$height, pk$sample, FUN = max), ]
    expect_identical(top$sample, c("A", "B"))
    expect_equal(top$mass, c(20000, 18000), tolerance = 1e-3)
})
