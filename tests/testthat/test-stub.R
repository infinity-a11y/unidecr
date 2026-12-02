test_that("unidecrVersion returns a single string", {
    res <- unidecrVersion()
    expect_type(res, "character")
    expect_length(res, 1L)
    expect_true(nzchar(res))
})
