test_that("massPeaks() adds spectra variables such as the sample", {
    sp <- .simSpectra()
    sp$sample <- c("A", "B")
    sp$ligand <- c(0, 10)
    res <- deconvoluteUniDec(sp, .simParam())
    pk <- massPeaks(res, spectraVariables = c("sample", "ligand"))
    expect_identical(colnames(pk)[1:3], c("spectrumIndex", "sample",
        "ligand"))
    expect_identical(pk$sample, c("A", "B")[pk$spectrumIndex])
    top <- pk[pk$height == ave(pk$height, pk$sample, FUN = max), ]
    expect_equal(top$mass[order(top$sample)], c(20000, 18000),
        tolerance = 1e-3)
    expect_identical(colnames(massPeaks(res))[-1L], colnames(pk)[-(1:3)])
    expect_true("ligand" %in% Spectra::spectraVariables(massSpectra(res)))
})

test_that("massPeaks() checks spectraVariables", {
    res <- deconvoluteUniDec(.simSpectra(), .simParam())
    expect_error(massPeaks(res, spectraVariables = "nope"), "nope")
    expect_error(massPeaks(res, spectraVariables = 1), "character")
    pk <- massPeaks(res, spectraVariables = "rtime")
    expect_identical(pk$rtime, c(10, 20)[pk$spectrumIndex])
    expect_identical(nrow(massPeaks(UniDecResult(),
        spectraVariables = "rtime")), 0L)
})
