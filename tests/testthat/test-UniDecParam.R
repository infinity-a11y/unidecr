test_that("UniDecParam() gives a valid object with UniDec's defaults", {
    p <- UniDecParam()
    expect_s4_class(p, "UniDecParam")
    expect_s4_class(p, "Param")
    expect_true(validObject(p))
    expect_identical(p, new("UniDecParam"))
    expect_identical(p@chargeRange, c(1L, 50L))
    expect_identical(p@massRange, c(5000, 500000))
    expect_identical(p@peakWidth, 0.85)
    expect_identical(p@iterations, 100L)
    expect_identical(p@peakMethod, "unidec")
})

test_that("UniDecParam() coerces whole numbers and single smash windows", {
    p <- UniDecParam(chargeRange = c(5, 29), iterations = 50,
        smashList = c(1000, 5))
    expect_identical(p@chargeRange, c(5L, 29L))
    expect_identical(p@iterations, 50L)
    expect_identical(p@smashList, matrix(c(1000, 5), 1L))
})

test_that("UniDecParam() rejects invalid settings", {
    expect_error(UniDecParam(chargeRange = c(50, 1)), "lower bound first")
    expect_error(UniDecParam(chargeRange = c(0, 10)), "1 or higher")
    expect_error(UniDecParam(massRange = 5000), "two numbers")
    expect_error(UniDecParam(massBinSize = 0), "positive")
    expect_error(UniDecParam(peakShape = "triangle"), "must be one of")
    expect_error(UniDecParam(smoothMethod = "loess"), "must be one of")
    expect_error(UniDecParam(peakMethod = c("unidec", "localMaxima")),
        "single value")
    expect_error(UniDecParam(linFlag = 7), "0 to 4")
    expect_error(UniDecParam(backgroundType = 6), "0 to 5")
    expect_error(UniDecParam(smashList = matrix(1:3, 1L)), "two columns")
    expect_error(UniDecParam(iterations = 2.5))
})

test_that("show() prints a grouped summary", {
    out <- capture.output(show(UniDecParam(mSig = 1, mOlig = 760)))
    expect_match(out[1L], "UniDecParam")
    expect_true(any(grepl("Preprocessing", out)))
    expect_true(any(grepl("Deconvolution", out)))
    expect_true(any(grepl("Peaks", out)))
    expect_true(any(grepl("chargeRange: 1, 50", out, fixed = TRUE)))
    ## Expert settings appear only when changed.
    expect_true(any(grepl("mOlig: 760", out, fixed = TRUE)))
    expect_false(any(grepl("zzSig", out, fixed = TRUE)))
})

test_that("the keyword map covers every slot once", {
    map <- unidecr:::.UNIDEC_PARAM_MAP
    expect_setequal(map$slot, methods::slotNames("UniDecParam"))
    expect_false(anyDuplicated(map$slot) > 0L)
    kw <- unlist(strsplit(map$keyword[nzchar(map$keyword)], " "))
    expect_false(anyDuplicated(kw) > 0L)
})

test_that("readUniDecConfig() reproduces each reference configuration", {
    ## Every keyword that unidecr reads must round-trip: file ->
    ## UniDecParam -> keyword list gives the values in the file.
    for (s in .paritySpectra()) {
        f <- .parityDir(s, "config.dat")
        cfg <- unidecr:::.readUniDecConfig(f)
        p <- readUniDecConfig(f)
        expect_true(validObject(p))
        out <- unidecr:::.paramToConfig(p)
        kw <- unlist(strsplit(unidecr:::.UNIDEC_PARAM_MAP$keyword, " "))
        kw <- intersect(setdiff(kw, "smashlist"), names(cfg))
        for (k in kw)
            expect_equal(out[[k]], as.numeric(cfg[[k]]),
                label = paste(s, k))
        expect_equal(out$numz, cfg$numz, label = paste(s, "numz"))
    }
})

test_that("keyword lists from UniDecParam drive the internal steps", {
    ## The preprocessing and peak settings read from a UniDecParam equal
    ## those read from the configuration file.
    for (s in .paritySpectra()) {
        f <- .parityDir(s, "config.dat")
        cfg <- unidecr:::.readUniDecConfig(f)
        out <- unidecr:::.paramToConfig(readUniDecConfig(f))
        expect_equal(unidecr:::.preprocessConfig(out),
            unidecr:::.preprocessConfig(cfg), label = s)
        expect_equal(unidecr:::.peakConfig(out),
            unidecr:::.peakConfig(cfg), label = s)
    }
})

test_that("UniDecParam() defaults equal Python UniDec's defaults", {
    cfg <- unidecr:::.paramToConfig(UniDecParam())
    expect_equal(cfg[c("startz", "endz", "numz", "massub", "masslb",
        "massbins", "mzsig", "psfun", "numit", "zzsig", "psig", "beta",
        "subtype", "subbuff", "linflag", "poolflag", "nativezub",
        "nativezlb", "peakwindow", "peakthresh", "rawflag")],
        list(startz = 1, endz = 50, numz = 50, massub = 500000,
            masslb = 5000, massbins = 10, mzsig = 0.85, psfun = 0,
            numit = 100, zzsig = 1, psig = 1, beta = 0, subtype = 2,
            subbuff = 0, linflag = 2, poolflag = 2, nativezub = 1000,
            nativezlb = -1000, peakwindow = 500, peakthresh = 0.1,
            rawflag = 0))
    expect_identical(cfg$smashflag, 0)
    expect_null(cfg$smashlist)
})

test_that("readUniDecConfig() stops for modes outside the 1D workflow", {
    f <- tempfile(fileext = ".dat")
    writeLines(c("imflag 1", "startz 1"), f)
    expect_error(readUniDecConfig(f), "ion mobility")
    writeLines(c("doubledec True"), f)
    expect_error(readUniDecConfig(f), "double deconvolution")
    writeLines(c("doubledec False", "isotopemode 0", "endz 20"), f)
    expect_identical(readUniDecConfig(f)@chargeRange, c(1L, 20L))
    writeLines(c("smashflag 1"), f)
    expect_warning(readUniDecConfig(f), "smash")
    expect_error(readUniDecConfig(tempfile()), "existing file")
})

test_that("readUniDecConfig() reads UniDec's fast output types", {
    f <- tempfile(fileext = ".dat")
    on.exit(unlink(f))
    x <- .simSpectrum()
    cfg <- list(startz = 5, endz = 30, masslb = 10000, massub = 30000)
    for (flag in 0:3) {
        writeLines(paste("rawflag", flag), f)
        expect_identical(readUniDecConfig(f)@rawFlag, flag %% 2L)
        ## The core gives the same masses with and without the grids.
        if (flag > 1L) {
            mass <- lapply(c(flag, flag - 2L), function(r) {
                cfg$rawflag <- r
                unidecr:::.runUniDecCore(x[, "mz"], x[, "intensity"],
                    cfg)$mass
            })
            expect_identical(mass[[1L]], mass[[2L]])
        }
    }
    writeLines("rawflag 4", f)
    expect_error(readUniDecConfig(f), "0 or 1")
    ## A file saved by MetaUniDec.
    meta <- .parityDir("quantify", "masses", "config.dat")
    expect_identical(unidecr:::.readUniDecConfig(meta)$rawflag, 2)
    expect_identical(readUniDecConfig(meta)@rawFlag, 0L)
})

test_that("readUniDecConfig() warns about mass lists it ignores", {
    f <- tempfile(fileext = ".dat")
    on.exit(unlink(f))
    writeLines(c("endz 20", "mfile C:/my data/masses.dat"), f)
    expect_warning(p <- readUniDecConfig(f),
        "uses a list of masses \\(mfile\\), which")
    expect_identical(p, UniDecParam(chargeRange = c(1, 20)))
    writeLines(c("manualfile man.dat", "mfile masses.dat"), f)
    w <- capture_warnings(readUniDecConfig(f))
    expect_length(w, 1L)
    expect_match(w, "(mfile) and manual charge assignments (manualfile)",
        fixed = TRUE)
    writeLines("endz 20", f)
    expect_silent(readUniDecConfig(f))
})

test_that("an empty m/z bound in a configuration file stays open", {
    f <- tempfile(fileext = ".dat")
    writeLines(c("minmz ", "maxmz 5000"), f)
    p <- readUniDecConfig(f)
    expect_identical(p@mzRange, c(NA, 5000))
    expect_true(is.na(unidecr:::.paramToConfig(p)$minmz))
})

test_that(".asNumber() converts without coercion warnings", {
    expect_identical(.asNumber(c("1", "-2.5", "1e-05", ".5", "100.")),
        c(1, -2.5, 1e-05, 0.5, 100))
    expect_identical(.asNumber(c("inf", "-Infinity", "nan")),
        c(Inf, -Inf, NaN))
    expect_identical(.asNumber(c("False", "", "C:\\data", NA)),
        rep(NA_real_, 4L))
    expect_identical(.asNumber(TRUE), 1)
    expect_identical(.asNumber(NULL), numeric())
    expect_no_warning(.asNumber(c("abc", "1x")))
})

test_that("readUniDecConfig() takes replacement settings", {
    f <- tempfile(fileext = ".dat")
    writeLines(c("startz 5", "endz 29", "peakthresh 0.2"), f)
    p <- readUniDecConfig(f, peakThreshold = 0.05, massBinSize = 2)
    expect_identical(p@peakThreshold, 0.05)
    expect_identical(p@massBinSize, 2)
    expect_identical(p@chargeRange, c(5L, 29L))
    expect_error(readUniDecConfig(f, 0.05), "must be named")
    expect_error(readUniDecConfig(f, notASetting = 1), "unused argument")
})

test_that("writeUniDecConfig() writes settings that read back the same", {
    f <- tempfile(fileext = "_conf.dat")
    on.exit(unlink(f))
    p <- UniDecParam()
    expect_identical(writeUniDecConfig(p, f), f)
    expect_identical(readUniDecConfig(f), p)
    p <- UniDecParam(mzRange = c(10600, 13100), chargeRange = c(50, 90),
        massRange = c(1e5, 2e6), massBinSize = 100, peakWidth = 5,
        peakShape = "lorentzian", normalizeData = FALSE,
        peakThreshold = 0.05)
    writeUniDecConfig(p, f)
    expect_identical(readUniDecConfig(f), p)
    lines <- readLines(f)
    expect_true("startz 50" %in% lines)
    expect_true("massbins 100" %in% lines)
    ## A configuration from UniDec survives a round trip.
    ref <- test_path("ref", "groel", "config.dat")
    skip_if_not(file.exists(ref))
    writeUniDecConfig(readUniDecConfig(ref), f)
    expect_identical(readUniDecConfig(f), readUniDecConfig(ref))
})

test_that("writeUniDecConfig() warns about what UniDec cannot hold", {
    f <- tempfile(fileext = "_conf.dat")
    on.exit(unlink(f))
    expect_warning(writeUniDecConfig(UniDecParam(peakMethod =
        "localMaxima", smoothMethod = "SavitzkyGolay"), f),
        "peakMethod = \"localMaxima\"")
    expect_warning(writeUniDecConfig(UniDecParam(smashList =
        cbind(1000, 5)), f), "smashList")
    expect_error(writeUniDecConfig(list(), f), "UniDecParam")
    expect_error(writeUniDecConfig(UniDecParam(), c(f, f)), "single")
})

test_that("the charge peak shape uses psfunz and reads the older zpsfn", {
    f <- tempfile(fileext = "_conf.dat")
    on.exit(unlink(f))
    writeLines(c("startz 5", "endz 29", "zpsfn 1"), f)
    expect_identical(readUniDecConfig(f)@zpsFn, 1L)
    writeLines(c("startz 5", "endz 29", "zpsfn 1", "psfunz 2"), f)
    expect_identical(readUniDecConfig(f)@zpsFn, 2L)
    writeUniDecConfig(UniDecParam(zpsFn = 1L), f)
    lines <- readLines(f)
    expect_true("psfunz 1" %in% lines)
    expect_false(any(startsWith(lines, "zpsfn")))
})
