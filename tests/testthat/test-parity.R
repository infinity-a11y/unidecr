## Parity with Python UniDec at the pinned tag (see D-012 and
## tools/parity/README.md). The tolerances are first guesses for
## single-precision results across platforms; tighten or justify them
## once the engine runs (January parity gate).

test_that("parity reference files are complete and readable", {
    spectra <- .paritySpectra()
    expect_true(length(spectra) >= 1L)
    prov <- read.dcf(.parityDir("PROVENANCE"))
    expect_match(prov[, "UniDecTag"], "^v\\.")
    for (s in spectra) {
        ref <- .readParityRef(s)
        expect_true(file.exists(ref$config))
        expect_named(ref$processed, c("mz", "intensity"))
        expect_named(ref$mass, c("mass", "intensity"))
        expect_identical(nrow(ref$fit), nrow(ref$processed))
        expect_identical(nrow(ref$peaks), ref$npeaks)
        expect_true(ref$rsquared > 0 && ref$rsquared <= 1)
    }
})

test_that("unidecr matches Python UniDec on the reference spectra", {
    run <- .parityEngine()
    skip_if(is.null(run), "engine binding not implemented yet")
    for (s in .paritySpectra()) {
        ref <- .readParityRef(s)
        obs <- run(ref$raw, ref$config)
        ## 1. Preprocessing: same m/z grid, same intensities.
        expect_equal(obs$processed$mz, ref$processed$mz,
            tolerance = 1e-6, label = paste(s, "processed m/z"))
        expect_lt(.maxRelDiff(obs$processed$intensity,
            ref$processed$intensity), 1e-4,
            label = paste(s, "processed intensity"))
        ## 2. Deconvolution core: mass distribution and fit.
        expect_equal(obs$mass$mass, ref$mass$mass, tolerance = 1e-6,
            label = paste(s, "mass axis"))
        expect_lt(.maxRelDiff(obs$mass$intensity, ref$mass$intensity),
            1e-3, label = paste(s, "mass intensity"))
        expect_lt(.maxRelDiff(obs$fit$fit, ref$fit$fit), 1e-3,
            label = paste(s, "fit"))
        expect_equal(obs$rsquared, ref$rsquared, tolerance = 1e-4,
            label = paste(s, "R squared"))
        ## 3. Peaks and scores.
        expect_identical(nrow(obs$peaks), nrow(ref$peaks))
        expect_equal(obs$peaks$mass, ref$peaks$mass, tolerance = 1e-6,
            label = paste(s, "peak masses"))
        expect_equal(obs$peaks$dscore, ref$peaks$dscore,
            tolerance = 1e-3, label = paste(s, "DScore"))
        expect_equal(obs$uniscore, ref$uniscore, tolerance = 1e-3,
            label = paste(s, "UniScore"))
    }
})
