test_that("fftwVersion returns a single FFTW 3 version string", {
    res <- fftwVersion()
    expect_type(res, "character")
    expect_length(res, 1L)
    expect_match(res, "^fftw-3\\.")
})

test_that("compiled functions cannot be called by a name as text", {
    expect_error(.Call("_unidecr_fftwVersion", PACKAGE = "unidecr"),
        "not available for .Call()", fixed = TRUE)
    expect_type(fftwVersion(), "character")
})
