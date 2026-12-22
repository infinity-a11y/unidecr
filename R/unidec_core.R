## Internal entry point to the UniDec deconvolution core (C, vendored in
## src/unidec/; bridge in src/unidec_core.cpp).

#' Run the UniDec deconvolution core on one spectrum
#'
#' Internal. Runs only the deconvolution step of UniDec on a spectrum that
#' is already preprocessed (cropped, smoothed, normalised, ...), exactly
#' as Python UniDec hands it to its C core. `.runUniDec()` runs the
#' whole workflow.
#'
#' @param mz `numeric`, m/z values in increasing order.
#'
#' @param intensity `numeric`, intensities, same length as `mz`.
#'
#' @param config either the path to a UniDec configuration file (the
#'     `_conf.dat` that UniDec writes, one `keyword value` pair per line),
#'     or a named `list` of such keywords and values, for example
#'     `list(startz = 1, endz = 50, mzsig = 0.85, massub = 5e5)`.
#'     Keywords not given keep UniDec's defaults. Unknown keywords are
#'     ignored, as in UniDec.
#'
#' @param verbose `logical(1)`, print the core's progress messages.
#'
#' @param threads `integer(1)`, OpenMP threads for the core (default 1).
#'     Set for this call only and restored afterwards: without it,
#'     OpenMP would use every core of the machine.
#'
#' @return A `list` with elements
#'     - `mass`: `data.frame` with columns `mass` and `intensity`, the
#'       deconvolved mass distribution;
#'     - `fit`: `numeric`, the fitted spectrum, one value per input point;
#'     - `baseline`: `numeric`, the fitted baseline (empty if none);
#'     - `peaks`: `data.frame` with columns `mass`, `height` and `dscore`,
#'       the peaks the core picks and scores with its own C code
#'       (UD_score.c). Python UniDec does not use these; unidecr picks and
#'       scores peaks with `.pickPeaks()` and `.scorePeaks()`, ports of
#'       the Python code;
#'     - `charges`: `integer`, the charge states of the grid columns;
#'     - `mzgrid`: `matrix`, intensity per input point (rows) and charge
#'       state (columns), as in UniDec's _grid.bin;
#'     - `massgrid`: `matrix`, intensity per mass (rows of `mass`) and
#'       charge state, as in UniDec's _massgrid.bin. Both grids are empty
#'       unless `rawflag` is 0 or 1;
#'     - `rsquared`, `uniscore`, `error`: `numeric(1)` fit statistics;
#'     - `iterations`: `integer(1)`, iterations run.
#'
#' @noRd
.runUniDecCore <- function(mz, intensity, config = list(),
    verbose = FALSE, threads = 1L) {
    if (!is.numeric(mz) || !is.numeric(intensity))
        stop("'mz' and 'intensity' must be numeric")
    if (length(mz) != length(intensity) || length(mz) < 2L)
        stop("'mz' and 'intensity' must have the same length >= 2")
    if (anyNA(mz) || anyNA(intensity) || !all(is.finite(mz)) ||
        !all(is.finite(intensity)))
        stop("'mz' and 'intensity' must not contain missing or ",
            "infinite values")
    if (is.unsorted(mz, strictly = TRUE))
        stop("'mz' must be strictly increasing")
    if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose))
        stop("'verbose' must be TRUE or FALSE")
    if (is.list(config)) {
        file <- tempfile("unidec_conf_", fileext = ".dat")
        on.exit(unlink(file), add = TRUE)
        .writeUniDecConfig(config, file)
        config <- file
    } else if (!is.character(config) || length(config) != 1L ||
        !file.exists(config)) {
        stop("'config' must be a named list or the path to an existing ",
            "UniDec configuration file")
    }
    threads <- .checkCount(threads, "threads")
    old <- .ompSetThreads(threads)
    on.exit(.ompSetThreads(old), add = TRUE)
    run <- function() .udRunCore(normalizePath(config), as.double(mz),
        as.double(intensity), verbose = verbose)
    if (verbose) run() else .runQuietly(run)
}

## Run the core without its console output. The core prints some notes
## and the reasons for its errors even in silent mode; the reasons become
## part of the R error, and problems it only prints become warnings.
.runQuietly <- function(run) {
    con <- textConnection(NULL, "w", local = TRUE)
    sink(con)
    on.exit({
        sink()
        close(con)
    })
    res <- tryCatch(run(), error = identity)
    out <- unique(textConnectionValue(con))
    if (inherits(res, "error")) {
        msg <- conditionMessage(res)
        ## UD_EXIT(10) in SetUpBlur(): nothing left to deconvolve.
        if (grepl("error code 10$", msg))
            stop("no data point fits a mass in 'massRange' with a charge ",
                "in 'chargeRange'; check these settings", call. = FALSE)
        stop(msg, "\n", sprintf("%s\n", out), call. = FALSE)
    }
    for (l in grep("^(ERROR|Invalid)", out, value = TRUE)) {
        if (grepl("No masses detected", l))
            warning("UniDec found no masses; check that the spectrum has ",
                "signal and that 'chargeRange' covers at least two of ",
                "its charge states", call. = FALSE)
        else warning("UniDec: ", l, call. = FALSE)
    }
    res
}

## A number as text for a configuration file, with as many digits as it
## needs to read back exactly and always with a decimal point, whatever
## getOption("OutDec") is.
.configNumber <- function(x) {
    for (d in c(15L, 17L)) {
        out <- format(x, digits = d, scientific = FALSE, trim = TRUE,
            decimal.mark = ".")
        if (as.numeric(out) == x)
            break
    }
    out
}

## Write a named list of UniDec configuration keywords as a file that
## UniDec's LoadConfig() reads: one "keyword value" pair per line.
.writeUniDecConfig <- function(config, file) {
    if (length(config) && (is.null(names(config)) ||
        any(!nzchar(names(config))) || anyDuplicated(names(config))))
        stop("'config' must be a list with unique names")
    ok <- vapply(config, function(x) length(x) == 1L && !is.na(x) &&
        (is.numeric(x) || is.logical(x) || is.character(x)), logical(1))
    if (!all(ok))
        stop("each 'config' value must be a single number, logical or ",
            "string; check: ", paste(names(config)[!ok], collapse = ", "))
    vals <- vapply(config, function(x) {
        if (is.logical(x)) x <- as.integer(x)
        if (is.numeric(x)) .configNumber(x) else as.character(x)
    }, character(1))
    if (any(grepl("[\r\n]", vals)))
        stop("'config' values must not contain line breaks")
    writeLines(paste(names(config), vals), file)
    invisible(file)
}
