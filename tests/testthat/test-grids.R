test_that("grids are packed and unpacked without loss", {
    m <- matrix(as.numeric(rnorm(600) > 1) * runif(600), 200L, 3L)
    m32 <- readBin(writeBin(as.vector(m), raw(), size = 4L), "double",
        n = length(m), size = 4L)
    m32 <- matrix(m32, 200L, 3L)
    p <- unidecr:::.packGrid(m32)
    expect_type(p, "raw")
    expect_identical(attr(p, "gridSize"), 4L)
    expect_identical(unidecr:::.unpackGrid(p), m32)
    expect_identical(dim(unidecr:::.unpackGrid(p)), c(200L, 3L))
    ## Values that are not single precision are kept as doubles.
    p <- unidecr:::.packGrid(m)
    expect_identical(attr(p, "gridSize"), 8L)
    expect_identical(unidecr:::.unpackGrid(p), m)
    ## Empty grids and plain matrices pass through.
    e <- matrix(numeric(), 0L, 0L)
    expect_identical(unidecr:::.packGrid(e), e)
    expect_identical(unidecr:::.unpackGrid(m), m)
})

test_that("results hold the core's grids, packed", {
    x <- .simSpectrum()
    p <- .simParam()
    core <- unidecr:::.runUniDec(x, unidecr:::.paramToConfig(p))$core
    r <- deconvoluteUniDec(x, p)@results[[1L]]
    expect_type(r$massgrid, "raw")
    expect_identical(unidecr:::.unpackGrid(r$massgrid), core$massgrid)
    expect_identical(unidecr:::.unpackGrid(r$mzgrid), core$mzgrid)
    expect_lt(as.numeric(object.size(r$massgrid)),
        as.numeric(object.size(core$massgrid)) / 4)
})
