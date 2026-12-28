## Two simulated spectra with an offset, and an empty one.
.rawSpectra <- function() {
    mz <- seq(900, 2200, by = 0.5)
    sim <- function(mass) {
        centres <- (mass + 10:20 * 1.007276467) / 10:20
        0.1 + rowSums(vapply(centres, function(m)
            exp(-(mz - m)^2 / (2 * 1.5^2)), numeric(length(mz))))
    }
    sd <- S4Vectors::DataFrame(msLevel = c(1L, 1L, 1L), rtime = 1:3)
    sd$mz <- list(mz, mz, numeric())
    sd$intensity <- list(sim(20000), sim(18000), numeric())
    Spectra::Spectra(sd)
}
.prepParam <- function(...)
    UniDecParam(mzRange = c(1000, 2100), backgroundWidth = 100,
        chargeRange = c(5, 30), massRange = c(10000, 30000), ...)

test_that("preprocessUniDec() queues UniDec's preprocessing", {
    sp <- .rawSpectra()
    p <- .prepParam()
    pp <- preprocessUniDec(sp, p)
    expect_s4_class(pp, "Spectra")
    expect_true(unidecr:::.hasUniDecPreprocessing(pp))
    expect_false(unidecr:::.hasUniDecPreprocessing(sp))
    ## Lazy: the backend still holds the raw data.
    expect_identical(Spectra::mz(Spectra::applyProcessing(sp))[[1L]],
        Spectra::mz(sp)[[1L]])
    cfg <- unidecr:::.paramToConfig(p)
    raw <- Spectra::peaksData(sp)
    obs <- Spectra::peaksData(pp)
    for (i in 1:2)
        expect_identical(obs[[i]],
            unidecr:::.preprocessUniDec(raw[[i]], cfg), label = i)
    expect_identical(nrow(obs[[3L]]), 0L)
    expect_identical(pp$rtime, sp$rtime)
})

test_that("preprocessUniDec() uses the method settings", {
    sp <- .rawSpectra()[1L]
    p <- .prepParam(smoothWidth = 2, smoothMethod = "SavitzkyGolay",
        backgroundMethod = "SNIP")
    obs <- Spectra::peaksData(preprocessUniDec(sp, p))[[1L]]
    exp <- unidecr:::.preprocessUniDec(Spectra::peaksData(sp)[[1L]],
        unidecr:::.paramToConfig(p), smoothMethod = "SavitzkyGolay",
        backgroundMethod = "SNIP")
    expect_identical(obs, exp)
})

test_that("deconvoluteUniDec() on preprocessed spectra matches one step", {
    sp <- .rawSpectra()[1:2]
    p <- .prepParam()
    a <- deconvoluteUniDec(sp, p)
    pp <- preprocessUniDec(sp, p)
    b <- deconvoluteUniDec(pp, p, preprocess = FALSE)
    expect_identical(a@results, b@results)
    expect_warning(deconvoluteUniDec(pp, p),
        "already have UniDec preprocessing")
    expect_error(deconvoluteUniDec(sp, p, preprocess = NA), "'preprocess'")
})

test_that("preprocess = FALSE hands the spectrum to the core unchanged", {
    sp <- .rawSpectra()[1L]
    r <- deconvoluteUniDec(sp, .prepParam(), preprocess = FALSE)
    expect_identical(unname(r@results[[1L]]$processed),
        unname(Spectra::peaksData(sp)[[1L]]))
})

test_that("preprocessUniDec() reproduces the reference preprocessing", {
    for (s in .paritySpectra()) {
        ref <- .readParityRef(s)
        sd <- S4Vectors::DataFrame(msLevel = 1L)
        sd$mz <- list(ref$raw$mz)
        sd$intensity <- list(ref$raw$intensity)
        pp <- preprocessUniDec(Spectra::Spectra(sd),
            readUniDecConfig(ref$config))
        exp <- unidecr:::.parityPreprocess(ref$raw, ref$config)
        obs <- Spectra::peaksData(pp)[[1L]]
        expect_identical(unname(obs[, "mz"]), exp$mz, label = s)
        expect_identical(unname(obs[, "intensity"]), exp$intensity,
            label = s)
    }
})
