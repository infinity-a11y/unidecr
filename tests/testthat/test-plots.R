.plotResult <- function(...) {
    mz <- seq(900, 2200, by = 0.5)
    centres <- (20000 + 10:20 * 1.007276467) / 10:20
    int <- rowSums(vapply(centres, function(m)
        exp(-(mz - m)^2 / (2 * 1.5^2)), numeric(length(mz))))
    deconvoluteUniDec(cbind(mz = mz, intensity = int),
        UniDecParam(chargeRange = c(5, 30), massRange = c(10000, 30000)),
        ...)
}

test_that("plots build from a result", {
    r <- .plotResult()
    for (f in list(plotUniDec, plotFit, plotMassSpectrum, plotChargeStates,
        plotMassPeaks)) {
        p <- f(r)
        expect_s3_class(p, "ggplot")
        expect_silent(ggplot2::ggplot_build(p))
    }
    b <- ggplot2::ggplot_build(plotUniDec(r))
    expect_identical(nlevels(b$layout$layout$panel), 3L)
    ## Peaks are drawn on the mass distribution and labelled.
    b <- ggplot2::ggplot_build(plotMassSpectrum(r))
    expect_identical(length(b$data), 3L)
    expect_identical(b$data[[3L]]$label, "20,000")
    expect_identical(length(ggplot2::ggplot_build(plotMassSpectrum(r,
        peaks = FALSE))$data), 1L)
    ## The charge state grid has one tile per mass and charge.
    cs <- ggplot2::ggplot_build(plotChargeStates(r))$data[[1L]]
    res <- r@results[[1L]]
    keep <- unidecr:::.massWindow(res)
    expect_identical(nrow(cs), length(keep) * length(res$charges))
    expect_true(length(keep) < nrow(res$mass))
    expect_true(all(res$mass[-keep, "intensity"] <=
        0.005 * max(res$mass[, "intensity"])))
})

test_that("plots check their input", {
    r <- .plotResult()
    expect_error(plotFit(r, 2L), "between 1 and 1")
    expect_error(plotFit(list()), "UniDecResult")
    expect_error(plotMassPeaks(list()), "UniDecResult")
    g <- .plotResult(keepGrids = FALSE)
    expect_error(plotChargeStates(g), "grids were not kept")
    expect_message(b <- ggplot2::ggplot_build(plotUniDec(g)),
        "left out")
    expect_identical(nlevels(b$layout$layout$panel), 2L)
    expect_error(plotUniDec(g, panels = "charges"), "grids were not kept")
    expect_error(plotUniDec(r, panels = "peaks"), "one or more of")
    expect_error(plotUniDec(r, panels = c("fit", "fit")), "at most once")
    expect_error(plotUniDec(r, panels = character()), "one or more of")
    expect_s3_class(plotMassPeaks(UniDecResult()), "ggplot")
})

test_that("plotUniDec() shows the chosen panels in their order", {
    r <- .plotResult()
    b <- ggplot2::ggplot_build(plotUniDec(r, panels = c("mass", "raw")))
    expect_identical(levels(b$layout$layout$panel),
        c("Mass distribution (Da)", "Input spectrum (m/z)"))
    raw <- Spectra::peaksData(spectra(r))[[1L]]
    d <- b$data[[1L]]
    expect_identical(sum(d$PANEL == 2L), nrow(raw))
    b <- ggplot2::ggplot_build(plotUniDec(r, panels = "charges"))
    expect_identical(nlevels(b$layout$layout$panel), 1L)
    b <- ggplot2::ggplot_build(plotUniDec(r, panels = c("raw", "fit",
        "mass", "charges")))
    expect_identical(nlevels(b$layout$layout$panel), 4L)
})
