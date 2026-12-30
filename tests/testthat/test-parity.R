## Parity with Python UniDec at the pinned tag (see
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
        ## Areas for each integration range and normalisation, centroids.
        area <- function(range, norm = 1) unidecr:::.normalizeAreas(
            unidecr:::.massAreas(m, p$mass, range), norm)
        auto <- c(-1, 1) * cfg$peakwindow
        expect_equal(area(auto), ref$params$area, tolerance = 1e-7,
            label = paste(s, "area"))
        expect_equal(area(auto, 2), ref$params$areaSum, tolerance = 1e-7,
            label = paste(s, "area, sum"))
        ## PARAM_RANGE in make_references.py.
        expect_equal(area(c(-20, 10) * cfg$massbins),
            ref$params$areaRange, tolerance = 1e-7,
            label = paste(s, "area, own range"))
        expect_equal(unidecr:::.peakCentroids(p, m), ref$params$centroid,
            tolerance = 1e-8, label = paste(s, "centroid"))
    }
})

test_that("peak values match Python UniDec on its own grids", {
    ## Same input as in Python, so the result must be the same. Only the
    ## GroEL grids are small enough to store.
    ref <- .readParityRef("groel")
    grid <- function(f) unname(as.matrix(.readGz(.parityDir("groel", f))))
    conf <- unidecr:::.readUniDecConfig(ref$config)
    cfg <- unidecr:::.peakConfig(conf)
    cfg$integratelb <- cfg$integrateub <- NA_real_
    p <- data.frame(mass = ref$peaks$mass, height = ref$peaks$height)
    p <- unidecr:::.peaksFwhm(p, as.matrix(ref$mass))
    p <- unidecr:::.measurePeaks(p, as.matrix(ref$mass),
        grid("massgrid.txt.gz"), grid("mzgrid.txt.gz"),
        ref$processed$mz, conf$startz:conf$endz, cfg)
    for (k in c("area", "centroid", "avgCharge", "sdCharge", "sdMass"))
        expect_equal(p[[k]], ref$params[[k]], tolerance = 1e-6, label = k)
})

## Tolerances for peaks and scores. Python UniDec gives its core the
## processed spectrum with six decimals. From the same input, everything
## must match closely (`strict`). unidecr itself does not round, and in
## some spectra the core amplifies that difference: a flat-topped peak
## can move by one mass bin, which shifts its scoring windows. The
## reference holds how much Python UniDec's own mass distribution changes
## without the rounding (`decimalsSensitivity`), and above 1e-4 the
## looser tolerances apply to the whole pipeline. Areas are in percent of
## the largest, centroids in mass bins, average charges and their spread
## in charges, the spread of the mass between charge states in mass bins.
## That spread is built from the bin in which each charge state is
## highest. Where two bins are nearly equal, rounding decides between
## them, so one bin is allowed in any case.
.peakTolerance <- function(strict) {
    if (strict)
        list(massBins = 0, dscore = 5e-4, partial = 5e-4, uniscore = 5e-4,
            area = 0.05, centroid = 0.01, charge = 1e-3, massSd = 1)
    else list(massBins = 1, dscore = 0.02, partial = 0.05,
        uniscore = 0.01, area = 0.5, centroid = 1, charge = 0.2,
        massSd = 3)
}

.expectSameAnalysis <- function(obs, ref, tol, label) {
    massbins <- unidecr:::.peakConfig(unidecr:::.readUniDecConfig(
        ref$config))$massbins
    expect_identical(nrow(obs$peaks), nrow(ref$peaks),
        label = paste(label, "number of peaks"))
    if (nrow(obs$peaks) != nrow(ref$peaks))
        return(invisible())
    expect_lte(max(abs(obs$peaks$mass - ref$peaks$mass)),
        tol$massBins * massbins, label = paste(label, "peak masses"))
    expect_lte(max(abs(obs$peaks$dscore - ref$peaks$dscore)),
        tol$dscore, label = paste(label, "DScore"))
    for (k in c("mscore", "uscore", "fscore", "cs_score"))
        expect_lte(max(abs(obs$peaks[[k]] - ref$peaks[[k]])),
            tol$partial, label = paste(label, k))
    expect_lte(abs(obs$uniscore - ref$uniscore), tol$uniscore,
        label = paste(label, "UniScore"))
    expect_equal(obs$rsquared, ref$rsquared, tolerance = 1e-3,
        label = paste(label, "R squared"))
    ## Peak values, with the automatic integration range.
    dif <- function(k) max(abs(obs$peaks[[k]] - ref$params[[k]]))
    expect_lte(dif("area"), tol$area, label = paste(label, "area"))
    expect_lte(dif("centroid"), tol$centroid * massbins,
        label = paste(label, "centroid"))
    expect_lte(dif("avgCharge"), tol$charge,
        label = paste(label, "average charge"))
    expect_lte(dif("sdCharge"), tol$charge,
        label = paste(label, "charge spread"))
    expect_lte(dif("sdMass"), tol$massSd * massbins,
        label = paste(label, "mass spread"))
}

.pipelineConfig <- function(ref) {
    cfg <- unidecr:::.readUniDecConfig(ref$config)
    cfg$integratelb <- cfg$integrateub <- NULL
    cfg
}

test_that("peaks and scores match Python UniDec on the core's input", {
    run <- .parityFun(".parityRun")
    skip_if(is.null(run), "pipeline not implemented yet")
    for (s in .paritySpectra()) {
        ref <- .readParityRef(s)
        obs <- run(ref$engineInput, .pipelineConfig(ref),
            preprocess = FALSE)
        .expectSameAnalysis(obs, ref, .peakTolerance(TRUE), s)
    }
})

test_that("peaks and scores match Python UniDec from the raw spectrum", {
    run <- .parityFun(".parityRun")
    skip_if(is.null(run), "pipeline not implemented yet")
    for (s in .paritySpectra()) {
        ref <- .readParityRef(s)
        obs <- run(ref$raw, .pipelineConfig(ref))
        expect_lt(.maxRelDiff(obs$processed$intensity,
            ref$processed$intensity), 1e-4,
            label = paste(s, "processed intensity"))
        .expectSameAnalysis(obs, ref,
            .peakTolerance(ref$decimalsSensitivity < 1e-4), s)
    }
})
