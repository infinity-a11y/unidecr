.species <- function() data.frame(name = c("A", "L"),
    mass = c(20000, 500), min = c(1, 0), max = c(2, 3))

test_that("matchSpecies() labels masses with combinations", {
    m <- matchSpecies(c(20001, 41003, 30000), .species(), tolerance = 10)
    expect_s4_class(m, "DataFrame")
    expect_identical(colnames(m), c("mass", "species", "matchMass",
        "matchError", "matchPpm", "nMatches", "counts"))
    expect_identical(m$species, c("A", "2 x A + 2 x L", NA))
    expect_equal(m$matchMass, c(20000, 41000, 21500))
    expect_equal(m$matchError, c(1, 3, 8500))
    expect_equal(m$matchPpm[1:2], c(50, 3 / 41000 * 1e6))
    expect_identical(m$nMatches, c(1L, 1L, 0L))
    expect_identical(m$counts, matrix(c(1L, 2L, NA, 0L, 2L, NA), 3L,
        dimnames = list(NULL, c("A", "L"))))
    expect_identical(nrow(matchSpecies(numeric(), .species(), 10)), 0L)
    expect_error(matchSpecies(20000, .species()), "tolerance")
    expect_error(matchSpecies(c(1, NA), .species(), 10), "finite")
})

test_that("the tolerance is exclusive and ppm adds to it", {
    sp <- data.frame(name = "A", mass = 1e5)
    expect_identical(matchSpecies(100010, sp, 10)$nMatches, 0L)
    expect_identical(matchSpecies(100009, sp, 10)$nMatches, 1L)
    expect_identical(matchSpecies(100009, sp, 0, ppm = 80)$nMatches, 0L)
    expect_identical(matchSpecies(100009, sp, 2, ppm = 80)$nMatches, 1L)
    expect_error(matchSpecies(1, sp, -1), "'tolerance'")
    expect_error(matchSpecies(1, sp, 1, ppm = NA), "'ppm'")
})

test_that("candidates = \"all\" lists every species, closest first", {
    sp <- data.frame(name = c("A", "B"), mass = c(1000, 490),
        max = c(1, 3))
    m <- matchSpecies(c(1001, 5000), sp, 30, candidates = "all")
    expect_identical(m$index, c(1L, 1L))
    expect_identical(m$species, c("A", "2 x B"))
    expect_identical(m$nMatches, c(2L, 2L))
    expect_equal(m$matchError, c(1, 21))
    none <- matchSpecies(5000, sp, 30, candidates = "all")
    expect_identical(dim(none), c(0L, ncol(m)))
})

test_that("prefer sets which of several species gives the label", {
    ## Two readings of one peak, 0.2 and 0.8 Da off.
    sp <- data.frame(name = c("P", "L1", "L2"),
        mass = c(20000, 133, 267), min = c(1, 0, 0), max = c(1, 3, 3))
    f <- function(x, prefer, ...)
        matchSpecies(x, sp, 2, prefer = prefer, ...)
    expect_identical(f(20266.2, "closest")$species, "P + 2 x L1")
    expect_identical(f(20266.2, "fewest")$species, "P + L2")
    expect_identical(f(20266.2, "listed")$species, "P + 2 x L1")
    expect_equal(f(20266.2, "fewest")$matchError, -0.8)
    expect_identical(f(20266.2, "fewest")$nMatches, 2L)
    ## The order of the rows decides for "listed", not the mass.
    expect_identical(matchSpecies(20266.2, sp[c(1L, 3L, 2L), ], 2,
        prefer = "listed")$species, "P + L2")
    expect_identical(f(20266.2, "fewest", candidates = "all")$species,
        c("P + L2", "P + 2 x L1"))
    ## Same number of copies: the closest mass decides.
    s2 <- data.frame(name = c("A", "B"), mass = c(100, 103))
    expect_identical(matchSpecies(102, s2, 5, prefer = "fewest")$species,
        "B")
    ## A rule never accepts a species outside the tolerance.
    for (p in c("closest", "fewest", "listed")) {
        m <- f(20300, p)
        expect_identical(m$species, NA_character_)
        expect_equal(m$matchMass, 20267)
        expect_identical(f(20267.9, p)$nMatches, 2L)
    }
    expect_error(f(1, "heaviest"), "should be one of")
    sh <- sp[-1L, ]
    expect_identical(matchShifts(c(20000, 20266.2), sh, 2)$shift,
        "2 x L1")
    expect_identical(matchShifts(c(20000, 20266.2), sh, 2,
        prefer = "fewest")$shift, "L2")
})

test_that("combine = FALSE takes each building block alone", {
    sp <- data.frame(name = c("A", "B"), mass = c(1000, 300),
        min = c(1, 2), max = c(2, 3))
    cand <- unidecr:::.massCombinations(sp, FALSE, "species")
    expect_equal(cand$mass, c(1000, 2000, 600, 900))
    expect_identical(unidecr:::.countLabels(cand$counts),
        c("A", "2 x A", "2 x B", "3 x B"))
    m <- matchSpecies(1600, sp, 5, combine = FALSE)
    expect_identical(m$nMatches, 0L)
    expect_identical(matchSpecies(1600, sp, 5)$species, "A + 2 x B")
})

test_that("tables of building blocks are checked", {
    f <- function(...) matchSpecies(1000, data.frame(...), 10)
    expect_error(matchSpecies(1, list(1), 1), "data.frame")
    expect_error(f(name = "A"), "lacks the column")
    expect_error(f(name = character(), mass = numeric()), "no rows")
    expect_error(f(name = c("A", "A"), mass = 1:2), "unique")
    expect_error(f(name = "A", mass = "1"), "numbers other than 0")
    expect_error(f(name = "A", mass = 0), "numbers other than 0")
    expect_error(f(name = "A", mass = 1, max = 1.5), "whole numbers")
    expect_error(f(name = "A", mass = 1, min = 3, max = 2),
        "whole numbers")
    expect_error(f(name = "A", mass = 1, max = 0), "no combination")
    expect_error(f(name = letters, mass = 1:26, max = 9),
        "combinations, more than 5,000,000")
    d <- S4Vectors::DataFrame(name = factor("A"), mass = 1000L)
    expect_identical(matchSpecies(1000, d, 10)$species, "A")
})

test_that("matches are stored in a UniDecResult", {
    r <- deconvoluteUniDec(.simSpectra(), .simParam())
    before <- massPeaks(r)
    sp <- data.frame(name = c("A", "gap"), mass = c(18000, 2000))
    m <- matchSpecies(r, sp, tolerance = 50)
    expect_true(validObject(m))
    two <- data.frame(name = c("A", "half"), mass = c(18010, 9000),
        max = c(1, 2))
    expect_identical(massPeaks(matchSpecies(r[2L], two, 50,
        prefer = "fewest"))$species, "A")
    expect_identical(massPeaks(matchSpecies(r[2L], two, 50))$species,
        "2 x half")
    pk <- massPeaks(m)
    expect_identical(pk[, colnames(before)], before)
    expect_identical(pk$species, c("A + gap", "A"))
    expect_identical(pk$counts[, "gap"], c(1L, 0L))
    expect_identical(massPeaks(m[2L])$species, "A")
    v <- massPeaks(m, spectraVariables = "rtime")
    expect_identical(colnames(v)[1:3], c("spectrumIndex", "rtime",
        "mass"))
    expect_identical(v$species, pk$species)
    ## Matching again replaces, picking peaks again drops the matches.
    expect_identical(massPeaks(matchSpecies(m, sp, 0))$species,
        c(NA_character_, NA_character_))
    expect_identical(massPeaks(pickPeaks(m)), before)
    expect_identical(length(matchSpecies(UniDecResult(), sp, 1)), 0L)
})

test_that("spectra without peaks can be matched", {
    r <- deconvoluteUniDec(.simSpectra(), .simParam())
    r@results[[1L]]$peaks <- r@results[[1L]]$peaks[0L, ]
    sp <- data.frame(name = "A", mass = 18000)
    pk <- massPeaks(matchSpecies(r, sp, tolerance = 50))
    expect_identical(pk$species, "A")
    expect_identical(nrow(matchShifts(r, sp, tolerance = 50)), 0L)
})

test_that("matchShifts() explains differences between peaks", {
    sh <- data.frame(name = c("Na", "lipid"), mass = c(21.98, 760.08),
        max = c(3, 2))
    x <- c(50760, 50000, 50782, 51000)
    m <- matchShifts(x, sh, tolerance = 5)
    expect_equal(m$massFrom, c(50000, 50760, 50782))
    expect_equal(m$massTo, c(50760, 50782, 51000))
    expect_identical(m$shift, c("lipid", "Na", NA))
    expect_equal(m$shiftError, c(-0.08, 0.02, 218 - 65.94))
    a <- matchShifts(x, sh, tolerance = 5, relativeTo = "all")
    expect_identical(a$shift, c("lipid", "Na + lipid", "Na"))
    expect_identical(matchShifts(x, sh, tolerance = 5,
        relativeTo = "all", combine = FALSE)$shift, c("lipid", "Na"))
    expect_identical(nrow(matchShifts(50000, sh, tolerance = 5)), 0L)
    expect_error(matchShifts(x, sh, 5, relativeTo = "highest"),
        "should be one of")
})

test_that("matchShifts() works on a UniDecResult", {
    r <- deconvoluteUniDec(.simSpectra(), .simParam())
    pk <- r@results[[1L]]$peaks[c(1L, 1L, 1L), ]
    pk$mass <- c(19000, 20000, 20500)
    pk$height <- c(10, 100, 20)
    r@results[[1L]]$peaks <- pk
    sh <- data.frame(name = "X", mass = 500, max = 3)
    m <- matchShifts(r, sh, tolerance = 5, relativeTo = "highest")
    expect_identical(m$spectrumIndex, c(1L, 1L))
    expect_equal(m$massFrom, c(19000, 20000))
    expect_equal(m$massTo, c(20000, 20500))
    expect_identical(m$shift, c("2 x X", "X"))
    expect_identical(nrow(matchShifts(r, sh, tolerance = 5,
        relativeTo = "all")), 3L)
    expect_identical(colnames(matchShifts(UniDecResult(), sh, 5)),
        colnames(m))
})

test_that("shifts can be selected from UniDec's mass table", {
    f <- system.file("extdata", "mass_table.csv", package = "unidecr")
    tab <- utils::read.csv(f, header = FALSE,
        col.names = c("name", "mass", "type"))
    expect_identical(nrow(tab), 273L)
    x <- c(100550, 101310, 101332)
    m <- matchShifts(x, tab[tab$type %in% c("Lipid", "Ion"), ],
        tolerance = 5)
    expect_identical(m$shift, c("POPC", "Na+"))
    ## All entries together are too many to combine, but fit one by one.
    expect_error(matchShifts(x, tab, tolerance = 5), "combine = FALSE")
    m <- matchShifts(x, tab, tolerance = 5, combine = FALSE)
    expect_identical(m$shift[1L], "POPC")
})

test_that("only columns named exactly 'min' and 'max' set the copies", {
    x <- data.frame(name = "A", mass = 100, maxObserved = 3)
    expect_identical(matchSpecies(200, x, 1)$nMatches, 0L)
    x$max <- 2
    expect_identical(matchSpecies(200, x, 1)$species, "2 x A")
})
