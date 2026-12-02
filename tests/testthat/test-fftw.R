test_that("fftwVersion returns a single FFTW 3 version string", {
    res <- fftwVersion()
    expect_type(res, "character")
    expect_length(res, 1L)
    expect_match(res, "^fftw-3\\.")
})
