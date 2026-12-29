## Parity of quantify() with UniDec's comparison of samples (MetaUniDec),
## on the reference spectra (make_references.py --quantify).

## UniDec's exnorm 0 to 4 and exchoice 0 and 1.
.EXNORM <- c("none", "sampleMax", "sampleSum", "peakMax", "peakSum")
.EXCHOICE <- c("height", "localMax")

## The peak settings of each peak list, as in QUANT_PEAKS.
.QUANT_PEAKS <- list(default = list(), peakSum = list(peakNorm = 2),
    unscaled = list(normalizeData = FALSE), absolute = list(
        normalizeData = FALSE, normThresh = 0, peakThreshold = 0.1))

.heights <- function(se) unname(SummarizedExperiment::assay(se, "height"))

## Compare the peaks on the sum with the reference `ref`: masses and
## widths may differ by `mass`, the spread between samples by `sdMass`.
.expectSamePeaks <- function(se, ref, mass, height, sdMass) {
    obs <- SummarizedExperiment::rowData(se)
    expect_identical(nrow(obs), nrow(ref))
    expect_lte(max(abs(obs$mass - ref$mass)), mass)
    expect_lte(max(abs(obs$fwhm - ref$fwhm)), mass)
    ## UniDec scales the heights to 1, unidecr to 100.
    expect_lte(max(abs(obs$height / 100 - ref$height)), height)
    expect_lte(max(abs(obs$sdMassSamples - ref$sdMassSamples)), sdMass)
}

## Read the samples as each block of reference heights and compare.
.expectSameHeights <- function(res, ref, tolerance) {
    blocks <- split(ref$heights, ref$heights[c("own", "exchoice",
        "window", "exnorm")], drop = TRUE)
    for (b in blocks) {
        s <- b[1L, ]
        se <- quantify(res, masses = if (s$own) b$mass,
            method = .EXCHOICE[s$exchoice + 1], window = s$window,
            normalize = .EXNORM[s$exnorm + 1])
        expect_identical(dim(se), c(nrow(b), length(ref$samples)))
        expect_lte(.maxRelDiff(.heights(se), as.matrix(b[ref$samples])),
            tolerance, label = paste(names(s)[1:4], s[1:4],
                collapse = " "))
    }
}

## UniDec scales each sample to a maximum of 1 before it integrates.
.expectSameAreas <- function(res, ref, tolerance) {
    top <- vapply(res@results, function(r) max(r$mass[, "intensity"]),
        numeric(1))
    se <- quantify(res, normalize = "none")
    obs <- sweep(SummarizedExperiment::assay(se, "area"), 2L, top, "/")
    expect_lte(.maxRelDiff(unname(obs), as.matrix(ref$areas[-1L])),
        tolerance)
}

test_that("quantify() equals MetaUniDec on the same mass distributions", {
    ref <- .readQuantifyCase("masses")
    res <- .fakeResult(lapply(ref$samples, function(s)
        as.matrix(.readParityRef(s)$mass)))
    res@param <- ref$param
    ## MetaUniDec computes in single precision.
    .expectSameHeights(res, ref, 1e-6)
    .expectSameAreas(res, ref, 1e-6)
    for (n in names(.QUANT_PEAKS)) {
        p <- ref$param
        for (k in names(.QUANT_PEAKS[[n]]))
            slot(p, k) <- as(.QUANT_PEAKS[[n]][[k]], class(slot(p, k)))
        res@param <- p
        .expectSamePeaks(quantify(res), ref$peaks[ref$peaks$settings == n,
            ], mass = 0, height = 1e-6, sdMass = 1e-3)
    }
})

test_that("deconvolution and quantify() equal MetaUniDec", {
    ref <- .readQuantifyCase("pipeline")
    input <- lapply(ref$samples, function(s) .readParityRef(s)$engineInput)
    sd <- S4Vectors::DataFrame(msLevel = rep(1L, length(input)))
    sd$mz <- lapply(input, function(x) x$mz)
    sd$intensity <- lapply(input, function(x) x$intensity)
    res <- deconvoluteUniDec(Spectra::Spectra(sd), ref$param,
        preprocess = FALSE, keepGrids = FALSE)
    ## The core rounds differently in each build. Moving its input by one
    ## single-precision step changes heights by up to 4e-4 and the spread
    ## by 0.3 Da. One mass bin, as for the peaks of a single spectrum.
    .expectSameHeights(res, ref, 2e-3)
    .expectSameAreas(res, ref, 2e-3)
    .expectSamePeaks(quantify(res), ref$peaks, mass = 10, height = 2e-3,
        sdMass = 10)
})
