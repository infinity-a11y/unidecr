test_that("the presets are those of Python UniDec", {
    ref <- utils::read.delim(.parityDir("presets.tsv"))
    expect_setequal(ref$preset, names(unidecr:::.UNIDEC_PRESETS))
    for (name in unique(ref$preset)) {
        r <- ref[ref$preset == name, ]
        cfg <- unidecr:::.paramToConfig(presetUniDecParam(name))
        expect_equal(unlist(cfg[r$keyword], use.names = FALSE), r$value,
            label = name)
        ## Everything else stays at the defaults.
        def <- unidecr:::.paramToConfig(UniDecParam())
        rest <- setdiff(names(def), c(r$keyword, "numz"))
        expect_identical(cfg[rest], def[rest], label = name)
    }
})

test_that("settings replace those of a preset", {
    p <- presetUniDecParam("nanodisc", mOlig = 678, peakThreshold = 0.05)
    expect_identical(p@mOlig, 678)
    expect_identical(p@peakThreshold, 0.05)
    expect_identical(p@chargeRange, c(1L, 30L))
    expect_error(presetUniDecParam("nanodisc", 678), "must be named")
    expect_error(presetUniDecParam("nanodisc", peakwidth = 1), "unused")
    expect_error(presetUniDecParam("native"), "lowResNative")
    expect_error(presetUniDecParam(), "'preset' must be one of")
})
