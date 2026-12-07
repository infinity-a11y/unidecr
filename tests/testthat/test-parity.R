## Parity with Python UniDec at the pinned tag (D-012, amended by D-013;
## tools/parity/README.md). Each step is compared on its own input, so a
## mismatch points to the step that caused it:
## 1. preprocessing: raw data -> processed spectrum;
## 2. deconvolution core: the exact float32 input the C core received ->
##    mass distribution, fit, R squared;
## 3. whole pipeline: raw data -> peaks and scores.

test_that("parity reference files are complete and readable", {
    spectra <- .paritySpectra()
    expect_true(length(spectra) >= 1L)
    prov <- read.dcf(.parityDir("PROVENANCE"))
    expect_match(prov[, "UniDecTag"], "^v\\.")
    for (s in spectra) {
        ref <- .readParityRef(s)
        expect_true(file.exists(ref$config))
        expect_named(ref$processed, c("mz", "intensity"))
        expect_named(ref$engineInput, c("mz", "intensity"))
        expect_identical(nrow(ref$engineInput), nrow(ref$processed))
        ## The engine input is the processed spectrum as Python passes it
        ## to the core: six decimals, then single precision.
        expect_lt(max(abs(ref$engineInput$intensity -
            ref$processed$intensity)), 1e-6, label = s)
        expect_named(ref$mass, c("mass", "intensity"))
        expect_identical(nrow(ref$fit), nrow(ref$processed))
        expect_identical(nrow(ref$peaks), ref$npeaks)
        expect_true(ref$rsquared > 0 && ref$rsquared <= 1)
        expect_true(is.finite(ref$massSensitivity) &&
            ref$massSensitivity >= 0)
        expect_true(is.finite(ref$fitSensitivity) &&
            ref$fitSensitivity >= 0)
    }
})

test_that("preprocessing matches Python UniDec", {
    run <- .parityFun(".parityPreprocess")
    skip_if(is.null(run), "preprocessing not implemented yet")
    for (s in .paritySpectra()) {
        ref <- .readParityRef(s)
        obs <- run(ref$raw, ref$config)
        expect_equal(obs$mz, ref$processed$mz, tolerance = 1e-6,
            label = paste(s, "processed m/z"))
        expect_lt(.maxRelDiff(obs$intensity, ref$processed$intensity),
            1e-4, label = paste(s, "processed intensity"))
    }
})

test_that("preprocessing variants match Python UniDec", {
    run <- .parityFun(".parityPreprocess")
    skip_if(is.null(run), "preprocessing not implemented yet")
    for (v in .parityPrepVariants()) {
        ref <- .readPrepVariant(v)
        obs <- run(ref$raw, ref$config)
        expect_identical(nrow(obs), nrow(ref$processed),
            label = paste(v, "number of points"))
        expect_equal(obs$mz, ref$processed$mz, tolerance = 1e-9,
            label = paste(v, "processed m/z"))
        expect_lt(.maxRelDiff(obs$intensity, ref$processed$intensity),
            1e-9, label = paste(v, "processed intensity"))
    }
})

test_that("deconvolution core matches Python UniDec", {
    run <- .parityFun(".parityCore")
    skip_if(is.null(run), "engine binding not implemented yet")
    for (s in .paritySpectra()) {
        ref <- .readParityRef(s)
        obs <- run(ref$engineInput, ref$config)
        ## Compare on the masses both axes share; only a few edge points
        ## with negligible intensity may differ between platforms.
        ax <- .sharedMassAxis(obs$mass, ref$mass)
        expect_gte(length(ax$ref), 0.99 * nrow(ref$mass),
            label = paste(s, "shared mass points"))
        expect_lte(ax$unsharedRef + ax$unsharedObs, 10L,
            label = paste(s, "unshared mass points"))
        expect_lt(ax$unsharedMax, 1e-4,
            label = paste(s, "intensity on unshared masses"))
        expect_equal(obs$mass$mass[ax$obs], ref$mass$mass[ax$ref],
            tolerance = 1e-6, label = paste(s, "mass axis"))
        expect_lt(.maxRelDiff(obs$mass$intensity[ax$obs],
            ref$mass$intensity[ax$ref]),
            .coreTolerance(ref$massSensitivity),
            label = paste(s, "mass intensity"))
        expect_lt(.maxRelDiff(obs$fit, ref$fit$fit),
            .coreTolerance(ref$fitSensitivity), label = paste(s, "fit"))
        expect_equal(obs$rsquared, ref$rsquared, tolerance = 1e-4,
            label = paste(s, "R squared"))
    }
})

test_that("peaks and scores match Python UniDec", {
    run <- .parityFun(".parityRun")
    skip_if(is.null(run), "pipeline not implemented yet")
    for (s in .paritySpectra()) {
        ref <- .readParityRef(s)
        obs <- run(ref$raw, ref$config)
        expect_identical(nrow(obs$peaks), nrow(ref$peaks))
        expect_equal(obs$peaks$mass, ref$peaks$mass, tolerance = 1e-6,
            label = paste(s, "peak masses"))
        expect_equal(obs$peaks$dscore, ref$peaks$dscore,
            tolerance = 1e-3, label = paste(s, "DScore"))
        expect_equal(obs$uniscore, ref$uniscore, tolerance = 1e-3,
            label = paste(s, "UniScore"))
    }
})
