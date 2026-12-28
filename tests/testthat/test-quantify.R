## Peaks across samples (R/quantify.R). The hand-made mass distributions
## below have known heights, so these tests do not run the core.

.assay <- function(se) SummarizedExperiment::assay(se, "height")
.rows <- function(se) SummarizedExperiment::rowData(se)

## A mass distribution with triangular peaks of half width 50 Da at
## `masses` with the given `heights`.
.massDist <- function(masses, heights, from = 10000, to = 12000,
    bin = 10) {
    m <- seq(from, to, by = bin)
    y <- numeric(length(m))
    for (i in seq_along(masses))
        y <- y + heights[i] * pmax(0, 1 - abs(m - masses[i]) / 50)
    cbind(mass = m, intensity = y)
}

## A UniDecResult that holds the mass distributions in `dists` and no
## grids, as after deconvoluteUniDec(keepGrids = FALSE).
.fakeResult <- function(dists, ...) {
    n <- length(dists)
    sd <- S4Vectors::DataFrame(msLevel = rep(1L, n), dose = seq_len(n))
    sd$mz <- rep(list(c(1, 2)), n)
    sd$intensity <- rep(list(c(1, 1)), n)
    none <- matrix(numeric(), 0L, 0L)
    results <- lapply(dists, function(d) list(processed = none, mass = d,
        fit = numeric(), baseline = numeric(), peaks = data.frame(),
        rsquared = 1, uniscore = 1, error = 0, iterations = 1L,
        charges = integer(), mzgrid = none, massgrid = none))
    new("UniDecResult", spectra = Spectra::Spectra(sd),
        param = UniDecParam(massRange = c(10000, 12000),
            peakWindow = 200, ...), results = results)
}

test_that("quantify() reads pooled peaks in every sample", {
    res <- .fakeResult(list(.massDist(c(10500, 11000), c(4, 1)),
        .massDist(c(10500, 11000), c(2, 3)),
        .massDist(11000, 5)))
    se <- quantify(res, normalize = "none")
    expect_s4_class(se, "SummarizedExperiment")
    expect_identical(.rows(se)$mass, c(10500, 11000))
    expect_identical(rownames(se), c("10500", "11000"))
    ## The peak missing in sample 3 is 0, not NA.
    expect_equal(unname(.assay(se)), rbind(c(4, 2, 0), c(1, 3, 5)))
    expect_identical(se$dose, 1:3)
    expect_false(any(c("mz", "intensity") %in%
        colnames(SummarizedExperiment::colData(se))))
    ## The sum is 6 and 9: heights on the sum are scaled to 100.
    expect_equal(.rows(se)$height, c(600 / 9, 100))
    expect_equal(.rows(se)$fwhm, c(60, 60))
    expect_equal(.rows(se)$sdMassSamples, c(0, 0))
    md <- S4Vectors::metadata(se)
    expect_equal(max(md$massSum[, "intensity"]), 1)
    expect_identical(md$normalize, "none")
})

test_that("quantify() normalises as UniDec's exnorm", {
    res <- .fakeResult(list(.massDist(c(10500, 11000), c(4, 1)),
        .massDist(c(10500, 11000), c(2, 3)),
        .massDist(11000, 5)))
    h <- rbind(c(4, 2, 0), c(1, 3, 5))
    v <- function(...) unname(.assay(quantify(res, ...)))
    expect_equal(v(), sweep(h, 2, c(4, 3, 5), "/"))
    expect_equal(v(normalize = "sampleMax"), v())
    expect_equal(v(normalize = "sampleSum"), sweep(h, 2, c(5, 5, 5), "/"))
    expect_equal(v(normalize = "peakMax"), sweep(h, 1, c(4, 5), "/"))
    expect_equal(v(normalize = "peakSum"), sweep(h, 1, c(6, 9), "/"))
    expect_error(quantify(res, normalize = "median"), "should be one of")
})

test_that("quantify() combines mass axes with different ranges", {
    full <- .fakeResult(list(.massDist(c(10500, 11000), c(4, 1)),
        .massDist(c(10500, 11000), c(2, 3))))
    cut <- .fakeResult(list(
        .massDist(c(10500, 11000), c(4, 1), 10300, 11400),
        .massDist(c(10500, 11000), c(2, 3), 10020, 11900)))
    a <- quantify(full, normalize = "none")
    b <- quantify(cut, normalize = "none")
    expect_equal(.assay(b), .assay(a))
    expect_equal(.rows(b), .rows(a))
    expect_identical(range(S4Vectors::metadata(b)$massSum[, "mass"]),
        c(10020, 11900))
    ## A sample whose axis ends before a peak has 0 there.
    short <- .fakeResult(list(.massDist(c(10500, 11000), c(4, 1)),
        .massDist(10500, 2, 10300, 10800)))
    expect_equal(unname(.assay(quantify(short, normalize = "none"))),
        rbind(c(4, 2), c(1, 0)))
    ## The core starts an axis at massRange[2] if all signal lies there,
    ## also if that is no multiple of the bin: it moves to the nearest.
    off <- .fakeResult(list(.massDist(10500, 1),
        cbind(mass = c(11503, 11513), intensity = c(2, 0))))
    expect_equal(unname(.assay(quantify(off, normalize = "none"))),
        rbind(c(1, 0), c(0, 2)))
    expect_identical(.rows(quantify(off))$mass, c(10500, 11500))
})

## The masses of `d` in single precision, as the core returns them.
.single <- function(d) {
    d[, "mass"] <- readBin(writeBin(d[, "mass"], raw(), size = 4L),
        "double", nrow(d), size = 4L)
    d
}

test_that("mass axes in single precision are combined", {
    dists <- lapply(c(100000.1, 100050.3), function(from) {
        m <- from + 0.1 * (0:4000)
        .single(cbind(mass = m, intensity = exp(-(m - 100200)^2 / 50)))
    })
    res <- .fakeResult(dists, massBinSize = 0.1)
    se <- quantify(res, normalize = "none")
    expect_identical(nrow(se), 1L)
    expect_equal(.rows(se)$mass, 100200, tolerance = 1e-6)
    expect_identical(rownames(se), "100200")
    expect_equal(as.vector(.assay(se)), c(1, 1), tolerance = 1e-3)
})

test_that("a peak on the first or last mass bin is read", {
    for (from in c(20019.9, 20000.7)) {
        m <- from + 0.1 * (0:20)
        up <- .single(cbind(mass = m, intensity = 0:20))
        down <- .single(cbind(mass = m, intensity = 20:0))
        res <- .fakeResult(list(up, down), massBinSize = 0.1)
        res@param@massRange <- c(20000, 21000)
        for (method in c("height", "localMax")) {
            ends <- quantify(res, masses = up[c(1L, 21L), "mass"],
                method = method, window = 0.1, normalize = "none")
            expect_equal(unname(.assay(ends)), if (method == "height")
                rbind(c(0, 20), c(20, 0)) else rbind(c(1, 20), c(20, 1)))
        }
        se <- quantify(res[1L], normalize = "none")
        expect_equal(.rows(se)$mass, from + 2)
        expect_equal(as.vector(.assay(se)), 20)
    }
})

test_that("a sample without masses adds nothing", {
    ## The core returns a placeholder axis then, off the grid.
    empty <- .massDist(numeric(), numeric(), 10005, 11995)
    res <- .fakeResult(list(.massDist(10500, 4), empty))
    se <- quantify(res)
    expect_equal(as.vector(.assay(se)), c(1, 0))
    expect_equal(.rows(se)$sdMassSamples, 0)
    none <- quantify(.fakeResult(list(empty, empty)))
    expect_identical(dim(none), c(0L, 2L))
    own <- quantify(.fakeResult(list(empty, empty)), masses = 10500)
    expect_equal(as.vector(.assay(own)), c(0, 0))
})

test_that("method = 'localMax' follows a shifted peak", {
    res <- .fakeResult(list(.massDist(10500, 4), .massDist(10500, 4),
        .massDist(10520, 2)))
    h <- function(...) as.vector(.assay(quantify(res, normalize = "none",
        ...)))
    expect_equal(h(), c(4, 4, 2 * 0.6))
    expect_equal(h(method = "localMax"), c(4, 4, 2 * 0.8))
    expect_equal(h(method = "localMax", window = 20), c(4, 4, 2))
    expect_equal(h(method = "localMax", window = 0), h())
    for (w in list(-1, NA, "10", c(1, 2)))
        expect_error(quantify(res, window = w), "'window'")
    ## Spread between samples: masses 10500, 10500, 10520 weighted by
    ## the heights after each sample is scaled to 1.
    expect_equal(.rows(quantify(res))$sdMassSamples,
        sqrt(mean((c(0, 0, 20) - 20 / 3)^2)))
})

test_that("the spread between samples weights unscaled spectra", {
    res <- .fakeResult(list(.massDist(10500, 3), .massDist(10520, 1)),
        normalizeData = FALSE)
    expect_equal(.rows(quantify(res))$sdMassSamples,
        sqrt(20^2 * 0.75 * 0.25))
    ## The sum then has the scale of the largest sample.
    expect_equal(max(S4Vectors::metadata(quantify(res))$massSum[,
        "intensity"]), 3)
})

test_that("quantify() reads masses given by the user", {
    res <- .fakeResult(list(.massDist(c(10500, 11000), c(4, 1)),
        .massDist(c(10500, 11000), c(2, 3))))
    se <- quantify(res, masses = c(B = 11003, A = 10498, 11500.25),
        normalize = "none")
    expect_identical(rownames(se), c("B", "A", "11500.25"))
    expect_identical(colnames(.rows(se)), "mass")
    expect_equal(unname(.assay(se)), rbind(c(1, 3), c(4, 2), c(0, 0)))
    expect_error(quantify(res, masses = c(10500, 13000)), "13000")
    ## Within massRange, but beyond the end of every distribution.
    short <- .fakeResult(list(.massDist(10500, 4, 10300, 10800)))
    expect_equal(as.vector(.assay(quantify(short,
        masses = c(10500, 11500)))), c(1, 0))
    ## A species that no sample has.
    for (n in c("peakMax", "peakSum"))
        expect_equal(unname(.assay(quantify(res,
            masses = c(10500, 11500), normalize = n)))[2L, ], c(0, 0))
    expect_error(quantify(res, masses = "10500"), "'masses'")
    expect_error(quantify(res, masses = NA_real_), "'masses'")
    expect_identical(dim(quantify(res, masses = numeric())), c(0L, 2L))
})

test_that("quantify() measures areas over the integration range", {
    res <- .fakeResult(list(.massDist(c(10500, 11000), c(4, 1)),
        .massDist(c(10500, 11000), c(2, 3)),
        .massDist(11000, 5)))
    area <- function(se) unname(SummarizedExperiment::assay(se, "area"))
    ## A triangle of half width 50 Da has 50 times its height.
    h <- rbind(c(4, 2, 0), c(1, 3, 5))
    se <- quantify(res, normalize = "none")
    expect_identical(SummarizedExperiment::assayNames(se),
        c("height", "area"))
    expect_equal(area(se), 50 * h)
    expect_equal(.rows(se)$area, c(600 / 9, 100))
    expect_equal(area(quantify(res, normalize = "sampleSum")),
        sweep(h, 2, colSums(h), "/"))
    expect_equal(area(quantify(res, masses = c(11000, 10500),
        method = "localMax", normalize = "none")), 50 * h[2:1, ])
    ## The upper half only, from the settings in param.
    p <- UniDecParam(massRange = c(10000, 12000), peakWindow = 200,
        integrationRange = c(0, NA))
    expect_equal(area(quantify(res, param = p, normalize = "none")),
        25 * h)
    ## An axis that ends within the range gives the part it covers.
    cut <- .fakeResult(list(.massDist(10500, 4),
        .massDist(10500, 4, 10000, 10500)))
    expect_equal(area(quantify(cut, normalize = "none")),
        rbind(c(200, 100)))
})

test_that("a mass between two bins reads the upper one, as the C core", {
    m <- c(10, 20, 30)
    expect_identical(.nearest(m, c(5, 14, 15, 20, 26, 40)),
        c(1L, 1L, 2L, 2L, 3L, 3L))
    expect_identical(.nearest(10, c(5, 15)), c(1L, 1L))
    expect_equal(.massHeights(cbind(mass = m, intensity = 1:3), 15), 2)
})

test_that("quantify() takes other peak settings without the grids", {
    res <- .fakeResult(list(.massDist(c(10500, 11000), c(4, 0.2)),
        .massDist(c(10500, 11000), c(4, 0.2))))
    expect_identical(.rows(quantify(res))$mass, 10500)
    p <- UniDecParam(massRange = c(10000, 12000), peakWindow = 200,
        peakThreshold = 0.01)
    expect_identical(.rows(quantify(res, param = p))$mass, c(10500, 11000))
    p <- UniDecParam(massRange = c(10000, 12500), peakWindow = 200)
    expect_error(quantify(res, param = p), "^quantify.*massRange")
    expect_error(quantify(res, param = list()), "UniDecParam")
    p <- UniDecParam(massRange = c(10000, 12000), peakWindow = 200,
        peakMethod = "localMaxima")
    res@param <- p
    expect_identical(.rows(quantify(res))$mass, c(10500, 11000))
})

test_that("the peak settings reach the picking on the sum", {
    pick <- function(res, ...) {
        p <- list(massRange = c(10000, 12000), peakWindow = 200,
            massBinSize = res@param@massBinSize)
        p[...names()] <- list(...)
        .rows(quantify(res, param = do.call(UniDecParam, p)))
    }
    two <- .fakeResult(list(.massDist(c(10500, 11000), c(4, 1))))
    expect_equal(pick(two, peakNorm = 2L)$height, c(80, 20))
    expect_equal(pick(two, peakNorm = 0L)$height, c(1, 0.25))
    ## An absolute threshold, on the sum scaled to 1.
    expect_equal(pick(two, peakThreshold = 0.3)$mass, 10500)
    raw <- .fakeResult(list(.massDist(c(10500, 11000), c(4, 1))),
        normalizeData = FALSE)
    raw3 <- function(thresh) nrow(.rows(quantify(raw, param =
        UniDecParam(massRange = c(10000, 12000), peakWindow = 200,
            normalizeData = FALSE, normThresh = 0,
            peakThreshold = thresh))))
    expect_identical(c(raw3(0.9), raw3(1.5), raw3(4.5)), c(2L, 1L, 0L))
    ## The window is in Da, whatever the bin size. (Up to 13 Da from its
    ## top the larger peak is higher than the smaller one.)
    fine <- .fakeResult(list(.massDist(c(10500, 10650), c(4, 3),
        bin = 2)), massBinSize = 2)
    expect_equal(pick(fine, peakWindow = 136)$mass, c(10500, 10650))
    expect_equal(pick(fine, peakWindow = 152)$mass, 10500)
    ## Settings of the localMaxima method.
    skew <- .fakeResult(list(cbind(mass = seq(10000, 12000, 10),
        intensity = replace(numeric(201), 50:53, c(1, 4, 3, 1)))))
    lm <- function(...) pick(skew, peakMethod = "localMaxima", ...)$mass
    expect_equal(lm(), 10500)
    expect_equal(lm(k = 1L), 10500 + 10 * (3 - 1) / 8)
})

test_that("colData and row names suit any input and locale", {
    res <- .fakeResult(list(.massDist(10500, 4)))
    sd <- S4Vectors::DataFrame(msLevel = 1L)
    sd$mz <- list(c(1, 2))
    sd$intensity <- list(c(1, 1))
    sd$foo <- list(c("a", "b"))
    res@spectra <- Spectra::Spectra(sd, peaksVariables = c("mz",
        "intensity", "foo"))
    se <- quantify(res)
    expect_false("foo" %in% colnames(SummarizedExperiment::colData(se)))
    old <- options(OutDec = ",")
    on.exit(options(old))
    expect_identical(rownames(quantify(res, masses = 11500.25)),
        "11500.25")
})

test_that("quantify() works on no, one and subset spectra", {
    expect_identical(dim(quantify(UniDecResult())), c(0L, 0L))
    res <- .fakeResult(list(.massDist(10500, 4), .massDist(11000, 2)))
    expect_equal(as.vector(.assay(quantify(res[2L], normalize = "none"))),
        2)
    expect_identical(quantify(res[2L])$dose, 2L)
})

test_that("quantify() follows a simulated titration", {
    ## A 20 kDa protein binds a 500 Da ligand: known shares.
    bound <- c(0, 0.25, 0.5, 1)
    sp <- .simSpectra(rep(20000, length(bound)))
    free <- .simSpectrum(20000)
    lig <- .simSpectrum(20500)
    sd <- Spectra::spectraData(sp, c("msLevel", "rtime"))
    sd$mz <- rep(list(free[, "mz"]), length(bound))
    sd$intensity <- lapply(bound, function(b)
        (1 - b) * free[, "intensity"] + b * lig[, "intensity"])
    res <- deconvoluteUniDec(Spectra::Spectra(sd), .simParam(peakWindow = 200),
        keepGrids = FALSE)
    se <- quantify(res, normalize = "sampleSum")
    expect_equal(.rows(se)$mass, c(20000, 20500), tolerance = 1e-3)
    expect_lt(max(abs(.assay(se)[2L, ] - bound)), 0.05)
    expect_lt(max(abs(SummarizedExperiment::assay(se, "area")[2L, ] -
        bound)), 0.05)
    own <- quantify(res, masses = c(free = 20000, bound = 20500),
        method = "localMax", normalize = "sampleSum")
    expect_lt(max(abs(.assay(own)["bound", ] - bound)), 0.05)
})

test_that("quantify() of one spectrum agrees with massPeaks()", {
    res <- deconvoluteUniDec(.simSpectra(20000), .simParam())
    se <- quantify(res, normalize = "none")
    pk <- massPeaks(res)
    expect_equal(.rows(se)$mass, pk$mass)
    expect_equal(.rows(se)$height, pk$height)
    expect_equal(.rows(se)$fwhm, pk$fwhm)
    expect_equal(.rows(se)$area, pk$area, tolerance = 1e-6)
    expect_equal(100 * as.vector(.assay(se)) / max(.assay(se)),
        pk$height)
})
