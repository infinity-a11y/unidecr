## Parity with Python UniDec at the pinned tag (D-012, amended by D-013;
## tools/parity/README.md). Each step is compared on its own input, so a
## mismatch points to the step that caused it:
## 1. preprocessing: raw data -> processed spectrum;
## 2. deconvolution core: the exact float32 input the C core received ->
##    mass distribution, fit, R squared;
## 3. peak picking on the reference mass distribution -> peaks, FWHM;
## 4. whole pipeline: raw data -> peaks and scores.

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

test_that("peak picking matches Python UniDec on its mass distribution", {
    ## Picking, normalisation and FWHM on the reference mass distribution:
    ## the same input as in Python, so the result must be the same.
    for (s in .paritySpectra()) {
        ref <- .readParityRef(s)
        cfg <- unidecr:::.peakConfig(unidecr:::.readUniDecConfig(
            ref$config))
        m <- as.matrix(ref$mass)
        p <- unidecr:::.pickPeaks(m, window = cfg$peakwindow,
            threshold = cfg$peakthresh, normthresh = cfg$normthresh,
            binsize = cfg$massbins)
        p <- unidecr:::.normalizePeaks(p, m, cfg$peaknorm)
        p <- unidecr:::.peaksFwhm(p$peaks, p$mass)
        expect_identical(nrow(p), nrow(ref$peaks), label = s)
        expect_equal(p$mass, ref$peaks$mass, tolerance = 1e-9,
            label = paste(s, "peak masses"))
        expect_equal(p$height, ref$peaks$height, tolerance = 1e-6,
            label = paste(s, "peak heights"))
        expect_equal(p$errorFWHM, ref$peaks$errorFWHM, tolerance = 1e-9,
            label = paste(s, "FWHM"))
    }
})

## Tolerances for peaks and scores from the whole pipeline. The core's
## output moves with rounding (D-013), and its input in Python UniDec is
## the processed spectrum written with six decimals, while unidecr
## passes it at full precision. On a well-conditioned spectrum (mass
## sensitivity below .WELL_CONDITIONED) peaks and scores still match
## closely. On an ill-conditioned one, a flat-topped peak can move by
## one mass bin, which shifts its scoring windows; scores then agree to
## the looser tolerances. The four partial scores move more than their
## product, the DScore.
.WELL_CONDITIONED <- 1e-4
.pipelineTolerance <- function(sensitivity) {
    if (sensitivity < .WELL_CONDITIONED)
        list(massBins = 0, dscore = 5e-4, partial = 5e-4, uniscore = 5e-4)
    else list(massBins = 1, dscore = 0.02, partial = 0.05,
        uniscore = 5e-3)
}

test_that("peaks and scores match Python UniDec", {
    run <- .parityFun(".parityRun")
    skip_if(is.null(run), "pipeline not implemented yet")
    for (s in .paritySpectra()) {
        ref <- .readParityRef(s)
        tol <- .pipelineTolerance(ref$massSensitivity)
        massbins <- unidecr:::.peakConfig(unidecr:::.readUniDecConfig(
            ref$config))$massbins
        obs <- run(ref$raw, ref$config)
        expect_lt(.maxRelDiff(obs$processed$intensity,
            ref$processed$intensity), 1e-4,
            label = paste(s, "processed intensity"))
        expect_identical(nrow(obs$peaks), nrow(ref$peaks),
            label = paste(s, "number of peaks"))
        if (nrow(obs$peaks) != nrow(ref$peaks))
            next
        expect_lte(max(abs(obs$peaks$mass - ref$peaks$mass)),
            tol$massBins * massbins, label = paste(s, "peak masses"))
        expect_lte(max(abs(obs$peaks$dscore - ref$peaks$dscore)),
            tol$dscore, label = paste(s, "DScore"))
        for (k in c("mscore", "uscore", "fscore", "cs_score"))
            expect_lte(max(abs(obs$peaks[[k]] - ref$peaks[[k]])),
                tol$partial, label = paste(s, k))
        expect_lte(abs(obs$uniscore - ref$uniscore), tol$uniscore,
            label = paste(s, "UniScore"))
        expect_equal(obs$rsquared, ref$rsquared, tolerance = 1e-3,
            label = paste(s, "R squared"))
    }
})
