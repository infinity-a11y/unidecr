## Ports of the cases in UniDec's tests/test_tools_peaks.py (nearest()
## and peakdetect()). Expected values are the ones in the Python tests;
## peakdetect() with norm=False is norm = 0 here, its default window of
## 10 points is given explicitly.

pm <- function(x, y) cbind(x, y)
pk <- function(mass, height) data.frame(mass = as.numeric(mass),
    height = as.numeric(height))
detect <- function(x, window = 10, threshold = 0, norm = 1)
    unidecr:::.peakDetectUniDec(x, window, threshold, norm)

test_that("nearest picks the closest point, also above the last", {
    a <- c(0, 1, 2)
    ## Python returns 0-based indices 1, 2, 2.
    expect_identical(unidecr:::.nearest(a, 1.1), 2L)
    expect_identical(unidecr:::.nearest(a, 1.9), 3L)
    expect_identical(unidecr:::.nearest(a, 2.1), 3L)
    expect_identical(unidecr:::.nearest(a, -1), 1L)
})

test_that("peak detection finds isolated peaks and edge peaks", {
    x <- pm(0:4, c(3, 0, 2, 0, 4))
    expect_equal(detect(x, window = 1, norm = 0), pk(c(0, 2, 4), c(3, 2, 4)))
})

test_that("of equal neighbours, peak detection keeps the first", {
    x <- pm(0:3, c(0, 2, 2, 0))
    expect_equal(detect(x, window = 1, norm = 0), pk(1, 2))
})

test_that("the peak detection threshold is strict", {
    x <- pm(0:4, c(0, 2, 0, 4, 0))
    expect_equal(detect(x, window = 1, threshold = 0.5), pk(3, 4))
})

test_that("the window suppresses smaller neighbours", {
    x <- pm(0:4, c(0, 3, 0, 4, 0))
    expect_equal(detect(x, window = 1, norm = 0), pk(c(1, 3), c(3, 4)))
    expect_equal(detect(x, window = 2, norm = 0), pk(3, 4))
})

test_that("peak detection handles empty, single and all-zero input", {
    expect_identical(nrow(detect(matrix(numeric(), 0L, 2L))), 0L)
    expect_equal(detect(pm(10, 2)), pk(10, 2))
    expect_identical(nrow(detect(pm(10:11, c(0, 0)))), 0L)
})
