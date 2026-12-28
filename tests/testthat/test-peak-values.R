## Areas, centroids, charges and the spread between charge states
## (.measurePeaks()), and the polarity check of deconvoluteUniDec().

mm <- function(mass, intensity) cbind(mass = mass, intensity = intensity)

test_that("areas cover the range from its start up to its end", {
    x <- mm(seq(0, 100, 10), c(0, 0, 0, 1, 2, 3, 2, 1, 0, 0, 0))
    ## Points 30 to 60: the upper end (70) is excluded, as in UniDec.
    expect_identical(unidecr:::.massAreas(x, 50, c(-20, 20)),
        10 * (1.5 + 2.5 + 2.5))
    ## One value per mass, for masses that are not peaks too.
    expect_identical(unidecr:::.massAreas(x, c(50, 5, 500), c(-20, 20)),
        c(65, 0, 0))
    ## A single point gives its intensity, an empty range 0.
    expect_identical(unidecr:::.massAreas(x, 50, c(-1, 1)), 3)
    expect_identical(unidecr:::.massAreas(x, 45, c(-1, 1)), 0)
    expect_identical(unidecr:::.massAreas(x, numeric(), c(-1, 1)),
        numeric())
})

test_that("areas are normalised by peakNorm", {
    a <- c(2, 6)
    expect_equal(unidecr:::.normalizeAreas(a, 1), c(100 / 3, 100))
    expect_equal(unidecr:::.normalizeAreas(a, 2), c(25, 75))
    expect_identical(unidecr:::.normalizeAreas(a, 0), a)
    expect_identical(unidecr:::.normalizeAreas(c(0, 0), 1), c(0, 0))
})

test_that("the mass spread compares the maxima of the charge states", {
    mass <- seq(0, 100, 10)
    g <- matrix(0, 11L, 3L)
    g[5L, 1L] <- 1
    g[7L, 2L] <- 1
    ## Below 1 % of the strongest charge state: ignored.
    g[9L, 3L] <- 0.005
    pk <- data.frame(mass = 50, errorFWHM = 20)
    expect_equal(unidecr:::.peakMassSd(pk, mass, g, 500), 10)
    g[, 2L] <- 0
    expect_identical(unidecr:::.peakMassSd(pk, mass, g, 500), 0)
    ## No signal.
    expect_identical(unidecr:::.peakMassSd(pk, mass, g * 0, 500),
        NA_real_)
})

test_that("charge intensities are interpolated on the m/z axis", {
    mz <- c(100, 200, 300)
    g <- cbind(c(0, 10, 20), c(4, 0, 0))
    ## Mass 298 with adduct mass 1: m/z 299 at charge 1, 150 at charge 2.
    expect_equal(unidecr:::.peakChargeIntensities(298, g, mz, 1:2, 1),
        matrix(c(19.9, 2), 1L))
    ## Outside the spectrum.
    expect_identical(unidecr:::.peakChargeIntensities(c(1000, 1), g, mz,
        1:2, 1), matrix(0, 2L, 2L))
    expect_identical(unidecr:::.weightedMeanSd(1:2, c(0, 0)),
        c(NA_real_, NA_real_))
})

test_that("massPeaks() returns the peak values", {
    res <- deconvoluteUniDec(.simSpectra(), .simParam())
    pk <- massPeaks(res)
    expect_identical(colnames(pk)[2:8], c("mass", "height", "area",
        "centroid", "avgCharge", "sdCharge", "sdMass"))
    top <- pk[pk$height == 100, ]
    expect_equal(top$mass, c(20000, 18000), tolerance = 1e-3)
    expect_equal(top$centroid, c(20000, 18000), tolerance = 1e-3)
    expect_equal(top$area, c(100, 100))
    ## Charges 10 to 20 with nearly equal intensity.
    expect_equal(top$avgCharge, c(15, 15), tolerance = 0.02)
    expect_true(all(top$sdCharge > 2.5 & top$sdCharge < 3.5))
    expect_true(all(top$sdMass < 10))
    ## They do not need the grids afterwards.
    r2 <- deconvoluteUniDec(.simSpectra(), .simParam(), keepGrids = FALSE)
    expect_identical(massPeaks(r2), pk)
    ## Peaks of the other peak method get them too.
    r3 <- pickPeaks(res, .simParam(peakMethod = "localMaxima", snr = 3))
    expect_false(anyNA(massPeaks(r3)$area))
})

test_that("integrationRange sets the area and can change afterwards", {
    ## Two species, one with a tenth of the signal.
    x <- .simSpectrum(20000)
    x[, "intensity"] <- x[, "intensity"] +
        0.3 * .simSpectrum(21000)[, "intensity"]
    res <- deconvoluteUniDec(x, .simParam())
    pk <- massPeaks(res)
    expect_identical(nrow(pk), 2L)
    wide <- pickPeaks(res, .simParam(integrationRange = c(-1500, 1500)))
    expect_identical(massPeaks(wide)$height, pk$height)
    ## The wide range counts both species for each peak.
    expect_equal(massPeaks(wide)$area, c(100, 100), tolerance = 0.01)
    expect_lt(min(pk$area), 50)
    ## A bound that is not given stays at the peak window.
    half <- pickPeaks(res, .simParam(integrationRange = c(NA, 500)))
    expect_identical(massPeaks(half), pk)
})

test_that("integrationRange is checked", {
    expect_error(UniDecParam(integrationRange = c(100, -100)),
        "lower bound first")
    expect_error(UniDecParam(integrationRange = c(0, 0)), "below")
    expect_error(UniDecParam(integrationRange = c(NA, -600)), "below")
    expect_error(UniDecParam(integrationRange = c(-Inf, 10)), "finite")
    expect_error(UniDecParam(integrationRange = 100), "two numbers")
})

test_that("integration bounds of UniDec configurations are read", {
    f <- tempfile(fileext = "_conf.dat")
    on.exit(unlink(f))
    range <- function(lines) {
        writeLines(c("startz 5", lines), f)
        readUniDecConfig(f)@integrationRange
    }
    expect_identical(range(c("integratelb -200.0", "integrateub 100")),
        c(-200, 100))
    ## Not set: -1 for both (UniDec 9.0.2), "auto" (later versions).
    unset <- c(NA_real_, NA_real_)
    expect_identical(range(c("integratelb -1.0", "integrateub -1.0")),
        unset)
    expect_identical(range(c("integratelb auto", "integrateub auto")),
        unset)
    expect_identical(range(character()), unset)
    p <- UniDecParam(integrationRange = c(-200, NA))
    writeUniDecConfig(p, f)
    expect_identical(readUniDecConfig(f), p)
})

test_that("deconvoluteUniDec() warns if polarity and adduct mass disagree", {
    sp <- .simSpectra()
    expect_no_warning(deconvoluteUniDec(sp, .simParam()))
    sp$polarity <- c(1L, 1L)
    expect_no_warning(deconvoluteUniDec(sp, .simParam()))
    sp$polarity <- c(1L, 0L)
    expect_warning(deconvoluteUniDec(sp, .simParam()),
        "1 of 2 spectra are in negative mode \\(first: 2\\)")
    sp$polarity <- c(NA, -1L)
    expect_no_warning(deconvoluteUniDec(sp, .simParam()))
    sp$polarity <- c(1L, 1L)
    expect_warning(deconvoluteUniDec(sp, .simParam(adductMass = -1.007276467)),
        "2 of 2 spectra are in positive mode.*adductMass = 1.007276467")
})

test_that("a negative adduct mass gives the mass in negative mode", {
    mz <- seq(900, 2200, by = 0.5)
    centres <- (20000 - 10:20 * 1.007276467) / 10:20
    int <- rowSums(vapply(centres, function(m)
        exp(-(mz - m)^2 / (2 * 1.5^2)), numeric(length(mz))))
    sd <- S4Vectors::DataFrame(msLevel = 1L, polarity = 0L)
    sd$mz <- list(mz)
    sd$intensity <- list(int)
    sp <- Spectra::Spectra(sd)
    expect_no_warning(res <- deconvoluteUniDec(sp,
        .simParam(adductMass = -1.007276467)))
    top <- massPeaks(res)[1L, ]
    expect_lte(abs(top$mass - 20000), 10)
    expect_equal(top$avgCharge, 15, tolerance = 0.02)
    ## With the default, about 2 Da per charge too low, and a warning.
    expect_warning(res <- deconvoluteUniDec(sp, .simParam()),
        "off by about 2.01 Da")
    expect_lt(massPeaks(res)$mass[1L], 19980)
})
