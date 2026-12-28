## Matching of masses to expected species and of mass differences to
## known shifts. The calculation is a port of UniDec's Mass and Oligomer
## Tools (unidec/tools.py: make_all_matches(), make_isolated_match(),
## match(); unidec/modules/unidecstructure.py: get_alts()).

## Largest number of combinations that are built at once.
.MAX_COMBINATIONS <- 5e6

#' Match masses to expected species
#'
#' @description
#' `matchSpecies()` names the peaks of a deconvolved spectrum. Given the
#' building blocks that are expected in the sample (for example a
#' subunit and a ligand), each with its mass and the possible number of
#' copies, it computes the mass of every combination and assigns to each
#' peak a combination that lies within the tolerance, by default the one
#' with the closest mass. This is the matching of UniDec's *Mass and
#' Oligomer Tools*.
#'
#' For a [UniDecResult], the matches are stored in the result and
#' [massPeaks()] returns them as further columns. Matching again replaces
#' them; `pickPeaks()` drops them, because the peaks change. For a
#' `numeric` vector of masses, `matchSpecies()` returns a table.
#'
#' @section Building blocks:
#'
#' `species` is a `data.frame` (or `DataFrame`) with one row per building
#' block and the columns
#'
#' - `name`: a unique name, used in the labels;
#' - `mass`: the mass of one copy in Da. Use average masses, as
#'   deconvolution of spectra without isotope resolution gives average
#'   masses;
#' - `min`, `max`: the smallest and largest number of copies. Without
#'   these columns, 0 and 1.
#'
#' A part that is always present, such as a cofactor, is a building block
#' with `min` and `max` of 1; it takes the place of the base offset in
#' UniDec's oligomer table.
#'
#' With `combine = TRUE`, all combinations of all building blocks are
#' considered (*mixed oligomers* in UniDec). With `combine = FALSE`, each
#' building block is taken alone (*isolated oligomers*), which also
#' serves for a list of complete species: one row per species, with
#' `min` and `max` of 1.
#'
#' @section Ambiguous matches:
#'
#' With many small building blocks, some combination fits almost every
#' mass. `nMatches` counts the combinations within the tolerance: a value
#' above 1 means that the mass alone does not decide between them. List
#' them with `candidates = "all"`.
#'
#' `prefer` sets which of them gives the label:
#'
#' - `"closest"` (default): the closest mass, as in UniDec;
#' - `"fewest"`: the smallest total number of copies, then the closest
#'   mass. Prefers simple explanations;
#' - `"listed"`: the order of the rows in `species`, with the preferred
#'   building blocks first. The combination with the fewest copies of the
#'   last building block wins, then with the fewest of the one before it,
#'   and so on.
#'
#' For example, with a protein of 20,000 Da and ligands of 133 and 267 Da
#' (in this order), a peak at 20,266.2 Da fits the protein with two copies
#' of the first ligand (0.2 Da off) or one copy of the second (0.8 Da
#' off). `"closest"` and `"listed"` choose the first, `"fewest"` the
#' second. The rule never makes a match out of a combination outside the
#' tolerance, and it does not change `nMatches`.
#'
#' @param object a [UniDecResult], or a `numeric` vector of masses in Da.
#'
#' @param species `data.frame` of building blocks, see below.
#'
#' @param tolerance `numeric(1)`, the largest accepted difference between
#'     a peak and a species in Da. A match must be closer than this. It
#'     has no default, because it depends on the instrument, the mass bin
#'     size and the adducts that stay on the molecule.
#'
#' @param ppm `numeric(1)`, a tolerance relative to the mass of the peak,
#'     in parts per million, added to `tolerance`. Default 0.
#'
#' @param combine `logical(1)`, combine different building blocks
#'     (default `TRUE`) or take each one alone (`FALSE`).
#'
#' @param prefer `character(1)`, which species gives the label if several
#'     lie within the tolerance: `"closest"` (default), `"fewest"` or
#'     `"listed"`, see *Ambiguous matches*.
#'
#' @param candidates for `numeric` masses: `"best"` (default) for one row
#'     per mass with the preferred species, or `"all"` for one row per
#'     mass and species within the tolerance, the preferred one first.
#'
#' @param ... not used; a further argument gives a warning.
#'
#' @return For a `UniDecResult`, the same object with the matches. For
#'     `numeric` masses, a `DataFrame` with the columns `mass` and those
#'     that [massPeaks()] shows after matching:
#'
#' - `species`: the label, for example `"2 x A + L"`; `NA` without a
#'   match;
#' - `matchMass`, `matchError`, `matchPpm`: the mass of the species, and
#'   the mass of the peak minus this mass in Da and in ppm. As in UniDec,
#'   peaks without a match show the values of the closest species;
#' - `nMatches`: the number of species within the tolerance;
#' - `counts`: an integer matrix with the number of copies of each
#'   building block (one column per building block); `NA` without a
#'   match.
#'
#' With `candidates = "all"`, a first column `index` gives the position
#' of the mass in `object`; masses without a match have no row.
#'
#' @seealso [matchShifts()] for differences between peaks.
#'
#' @references Marty MT, Baldwin AJ, Marklund EG, Hochberg GKA, Benesch
#'     JLP, Robinson CV (2015). Bayesian deconvolution of mass and ion
#'     mobility spectra: from binary interactions to polydisperse
#'     ensembles. *Analytical Chemistry* 87(8), 4370-4376.
#'     \doi{10.1021/acs.analchem.5b00140}
#'
#' @examples
#' ## A protein A of 20 kDa that forms dimers and binds up to 3 ligands.
#' species <- data.frame(name = c("A", "ligand"), mass = c(20000, 500),
#'     min = c(1, 0), max = c(2, 3))
#' m <- matchSpecies(c(20001, 41003, 30000), species, tolerance = 10)
#' m
#' m$counts
#'
#' ## Two ways to read one peak.
#' species <- data.frame(name = c("P", "L1", "L2"),
#'     mass = c(20000, 133, 267), min = c(1, 0, 0), max = c(1, 3, 3))
#' matchSpecies(20266.2, species, tolerance = 2, candidates = "all")
#' matchSpecies(20266.2, species, tolerance = 2, prefer = "fewest")$species
#'
#' ## The same on a deconvolved spectrum.
#' mz <- seq(900, 2200, by = 0.5)
#' centres <- (20000 + 10:20 * 1.007276467) / 10:20
#' intensity <- rowSums(sapply(centres, function(m)
#'     exp(-(mz - m)^2 / (2 * 1.5^2))))
#' res <- deconvoluteUniDec(cbind(mz = mz, intensity = intensity),
#'     UniDecParam(chargeRange = c(5, 30), massRange = c(10000, 30000)))
#' protein <- data.frame(name = "protein", mass = 20000, max = 2)
#' res <- matchSpecies(res, protein, tolerance = 20)
#' massPeaks(res)[, c("mass", "species", "matchError", "nMatches")]
#'
#' @name matchSpecies
NULL

#' @rdname matchSpecies
#'
#' @exportMethod matchSpecies
setMethod("matchSpecies", "numeric", function(object, species, tolerance,
    ppm = 0, combine = TRUE, prefer = c("closest", "fewest", "listed"),
    candidates = c("best", "all"), ...) {
    chkDots(...)
    prefer <- match.arg(prefer)
    candidates <- match.arg(candidates)
    .checkMasses(object)
    cand <- .massCombinations(species, combine, "species")
    tol <- .matchTolerance(object, tolerance, ppm)
    if (candidates == "best")
        return(cbind(DataFrame(mass = as.numeric(object)),
            .bestMatches(object, cand, tol, prefer)))
    .allMatches(object, cand, tol, prefer)
})

#' @rdname matchSpecies
#'
#' @exportMethod matchSpecies
setMethod("matchSpecies", "UniDecResult", function(object, species,
    tolerance, ppm = 0, combine = TRUE,
    prefer = c("closest", "fewest", "listed"), ...) {
    chkDots(...)
    prefer <- match.arg(prefer)
    cand <- .massCombinations(species, combine, "species")
    object@results <- lapply(object@results, function(r) {
        m <- .peakTable(r$peaks)$mass
        r$matches <- .bestMatches(m, cand,
            .matchTolerance(m, tolerance, ppm), prefer)
        r
    })
    object
})

#' Match mass differences to known shifts
#'
#' @description
#' `matchShifts()` explains the distances between peaks. It takes the
#' mass differences between pairs of peaks and looks them up in a table
#' of known mass shifts, such as adducts, lipids or drugs. The mass of
#' the molecule itself need not be known; if it is, use [matchSpecies()].
#'
#' `shifts` should hold only the shifts that make sense for the sample,
#' because a long list explains almost every difference by chance.
#' UniDec's own table of 273 common masses and shifts (buffers, cofactors,
#' detergents, ions, lipids, protein modifications and glycans) is
#' included as an example file to select from, see the examples. It has
#' the columns name, mass and type, without a header. Some of its masses
#' are rounded, so check those that matter for the analysis.
#'
#' Differences are taken from the lighter to the heavier peak, so they are
#' never negative. For a loss, give its mass as a positive number.
#'
#' @param object a [UniDecResult], or a `numeric` vector of masses in Da.
#'
#' @param shifts `data.frame` of mass shifts with the columns `name`,
#'     `mass` (in Da) and, optionally, `min` and `max`, the smallest and
#'     largest number of times the shift can occur between two peaks
#'     (default 0 and 1), as for `species` in [matchSpecies()].
#'
#' @param tolerance `numeric(1)`, the largest accepted error of a
#'     difference in Da. A match must be closer than this. Both peaks
#'     contribute to the error, by up to one mass bin together.
#'
#' @param relativeTo `character(1)`, the pairs of peaks to compare:
#'     `"previous"` (default), each peak with the next lighter peak;
#'     `"highest"`, each peak with the highest peak of its spectrum (only
#'     for a `UniDecResult`); `"all"`, every pair of peaks.
#'
#' @param combine `logical(1)`, also consider sums of different shifts
#'     (default `TRUE`).
#'
#' @param prefer `character(1)`, which shift gives the label if several
#'     lie within the tolerance: `"closest"` (default), `"fewest"` or
#'     `"listed"`, as in [matchSpecies()].
#'
#' @param ... not used; a further argument gives a warning.
#'
#' @return A `DataFrame` with one row per pair of peaks: for a
#'     `UniDecResult` the `spectrumIndex`; the mass of the lighter
#'     (`massFrom`) and heavier peak (`massTo`); their `difference`; the
#'     label of the `shift` (`NA` without a match); its mass
#'     (`shiftMass`; without a match, of the closest shift); the difference
#'     minus this mass (`shiftError`); the number of shifts within the
#'     tolerance (`nMatches`); and the integer matrix `counts` with the number
#'     of times each shift occurs. With `relativeTo = "all"`, only pairs with a
#'     match are returned.
#'
#' @seealso [matchSpecies()]
#'
#' @examples
#' shifts <- data.frame(name = c("Na", "lipid"), mass = c(21.98, 760.08),
#'     max = c(3, 2))
#' matchShifts(c(50000, 50760, 50782, 51000), shifts, tolerance = 5)
#'
#' ## Select shifts from UniDec's table.
#' file <- system.file("extdata", "mass_table.csv", package = "unidecr")
#' tab <- read.csv(file, header = FALSE,
#'     col.names = c("name", "mass", "type"))
#' table(tab$type)
#' matchShifts(c(50000, 50760, 50782), tab[tab$type == "Lipid", ],
#'     tolerance = 5)
#'
#' @name matchShifts
NULL

#' @rdname matchShifts
#'
#' @exportMethod matchShifts
setMethod("matchShifts", "numeric", function(object, shifts, tolerance,
    relativeTo = c("previous", "all"), combine = TRUE,
    prefer = c("closest", "fewest", "listed"), ...) {
    chkDots(...)
    relativeTo <- match.arg(relativeTo)
    prefer <- match.arg(prefer)
    .checkMasses(object)
    cand <- .massCombinations(shifts, combine, "shifts")
    .shiftTable(as.numeric(object), NULL, cand, tolerance, relativeTo,
        prefer)
})

#' @rdname matchShifts
#'
#' @exportMethod matchShifts
setMethod("matchShifts", "UniDecResult", function(object, shifts,
    tolerance, relativeTo = c("previous", "highest", "all"),
    combine = TRUE, prefer = c("closest", "fewest", "listed"), ...) {
    chkDots(...)
    relativeTo <- match.arg(relativeTo)
    prefer <- match.arg(prefer)
    cand <- .massCombinations(shifts, combine, "shifts")
    out <- lapply(seq_along(object@results), function(i) {
        p <- .peakTable(object@results[[i]]$peaks)
        d <- .shiftTable(p$mass, p$height, cand, tolerance, relativeTo,
            prefer)
        cbind(DataFrame(spectrumIndex = rep(i, nrow(d))), d)
    })
    if (!length(out))
        out <- list(cbind(DataFrame(spectrumIndex = integer()),
            .shiftTable(numeric(), NULL, cand, tolerance, relativeTo,
                prefer)))
    do.call(rbind, out)
})

## ---- Combinations -------------------------------------------------------

## Check a table of building blocks (`what` is its argument name) and
## return it as a data.frame with the columns name, mass, min and max.
.checkBlocks <- function(x, what) {
    if (!is.data.frame(x) && !is(x, "DataFrame"))
        stop("'", what, "' must be a data.frame", call. = FALSE)
    miss <- setdiff(c("name", "mass"), colnames(x))
    if (length(miss))
        stop("'", what, "' lacks the column(s) ",
            paste(miss, collapse = ", "), call. = FALSE)
    n <- nrow(x)
    if (!n)
        stop("'", what, "' has no rows", call. = FALSE)
    out <- data.frame(name = as.character(x$name), mass = x$mass,
        min = if (is.null(x[["min"]])) 0 else x[["min"]],
        max = if (is.null(x[["max"]])) 1 else x[["max"]])
    if (anyNA(out$name) || !all(nzchar(out$name)) ||
        anyDuplicated(out$name))
        stop("the names in '", what, "' must be unique and not empty",
            call. = FALSE)
    if (!is.numeric(out$mass) || !all(is.finite(out$mass)) ||
        any(out$mass == 0))
        stop("the masses in '", what, "' must be numbers other than 0",
            call. = FALSE)
    ok <- is.numeric(out$min) && is.numeric(out$max) &&
        all(is.finite(c(out$min, out$max))) &&
        all(c(out$min, out$max) == round(c(out$min, out$max))) &&
        all(out$min >= 0 & out$max >= out$min)
    if (!ok)
        stop("'min' and 'max' in '", what, "' must be whole numbers ",
            "with 0 <= min <= max", call. = FALSE)
    out
}

## All combinations of the building blocks: a list with `mass` and the
## integer matrix `counts` (one column per building block), in UniDec's
## order (the count of the last one changes fastest). Combinations
## without any building block or with a mass of 0 or less are left out.
.massCombinations <- function(x, combine, what) {
    .checkFlag(combine, "combine")
    x <- .checkBlocks(x, what)
    k <- nrow(x)
    len <- x$max - x$min + 1
    total <- if (combine) prod(len) else sum(len)
    if (total > .MAX_COMBINATIONS)
        stop("'", what, "' gives ", format(total, big.mark = ","),
            " combinations, more than ",
            format(.MAX_COMBINATIONS, big.mark = ",", scientific = FALSE),
            "; use fewer rows, narrow 'min' and 'max', or set ",
            "'combine = FALSE'", call. = FALSE)
    counts <- matrix(0L, total, k, dimnames = list(NULL, x$name))
    mass <- numeric(total)
    end <- 0
    for (j in seq_len(k)) {
        v <- seq.int(x$min[j], x$max[j])
        if (combine) {
            counts[, j] <- rep(rep(v, each = prod(len[-seq_len(j)])),
                length.out = total)
        } else {
            counts[end + seq_len(len[j]), j] <- as.integer(v)
            end <- end + len[j]
        }
        mass <- mass + counts[, j] * x$mass[j]
    }
    keep <- rowSums(counts) > 0 & mass > 0
    if (!any(keep))
        stop("'", what, "' gives no combination with a mass above 0",
            call. = FALSE)
    list(mass = mass[keep], counts = counts[keep, , drop = FALSE])
}

## Labels of the rows of a count matrix, such as "2 x A + B".
.countLabels <- function(counts) {
    nm <- colnames(counts)
    vapply(seq_len(nrow(counts)), function(i) {
        n <- counts[i, ]
        if (anyNA(n))
            return(NA_character_)
        on <- n > 0L
        paste0(ifelse(n[on] == 1L, "", paste(n[on], "x ")), nm[on],
            collapse = " + ")
    }, character(1))
}

## ---- Matching -----------------------------------------------------------

.checkMasses <- function(x) {
    if (!all(is.finite(x)))
        stop("the masses must be finite numbers", call. = FALSE)
    invisible(TRUE)
}

## Tolerance in Da for each mass.
.matchTolerance <- function(mass, tolerance, ppm = 0) {
    for (nm in c("tolerance", "ppm")) {
        v <- get(nm)
        if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < 0)
            stop("'", nm, "' must be a number of 0 or more", call. = FALSE)
    }
    tolerance + abs(mass) * ppm * 1e-6
}

## The combinations closer than `tol`, as indices into `cand`, the
## preferred one first. `d` holds the absolute errors of all of them.
## Combinations that the rule leaves tied stay in UniDec's order. For
## "fewest", errors are rounded, so that floating-point noise does not
## decide between equally close masses.
.rankMatches <- function(d, tol, cand, prefer) {
    h <- which(d < tol)
    if (length(h) < 2L)
        return(h)
    counts <- cand$counts[h, , drop = FALSE]
    keys <- switch(prefer,
        closest = list(d[h]),
        fewest = list(rowSums(counts), round(d[h], 6L)),
        listed = lapply(rev(seq_len(ncol(counts))),
            function(j) counts[, j]))
    h[do.call(order, keys)]
}

## The preferred combination for each mass; without one closer than `tol`
## the closest mass, but no counts.
.bestMatches <- function(mass, cand, tol, prefer) {
    n <- length(mass)
    best <- integer(n)
    nm <- integer(n)
    for (i in seq_len(n)) {
        d <- abs(mass[i] - cand$mass)
        h <- .rankMatches(d, tol[i], cand, prefer)
        nm[i] <- length(h)
        best[i] <- if (nm[i]) h[1L] else which.min(d)
    }
    counts <- cand$counts[best, , drop = FALSE]
    counts[nm == 0L, ] <- NA_integer_
    .matchTable(mass, cand$mass[best], counts, nm)
}

## Every combination closer than `tol`, one row each, the preferred one
## first.
.allMatches <- function(mass, cand, tol, prefer) {
    hits <- lapply(seq_along(mass), function(i)
        .rankMatches(abs(mass[i] - cand$mass), tol[i], cand, prefer))
    nm <- lengths(hits)
    idx <- rep(seq_along(mass), nm)
    h <- as.integer(unlist(hits))
    cbind(DataFrame(index = idx, mass = as.numeric(mass)[idx]),
        .matchTable(mass[idx], cand$mass[h],
            cand$counts[h, , drop = FALSE], nm[idx]))
}

.matchTable <- function(mass, matchMass, counts, nMatches) {
    err <- mass - matchMass
    out <- DataFrame(species = .countLabels(counts),
        matchMass = matchMass, matchError = err,
        matchPpm = err / matchMass * 1e6, nMatches = nMatches)
    out$counts <- counts
    out
}

## The table of matchShifts() for the peaks of one spectrum.
.shiftTable <- function(mass, height, cand, tolerance, relativeTo,
    prefer) {
    p <- .peakPairs(mass, height, relativeTo)
    d <- mass[p$to] - mass[p$from]
    m <- .bestMatches(d, cand, .matchTolerance(d, tolerance), prefer)
    out <- DataFrame(massFrom = mass[p$from], massTo = mass[p$to],
        difference = d, shift = m$species, shiftMass = m$matchMass,
        shiftError = m$matchError, nMatches = m$nMatches)
    out$counts <- m$counts
    if (relativeTo == "all")
        out <- out[out$nMatches > 0L, , drop = FALSE]
    out
}

## Pairs of peaks to compare, from the lighter to the heavier one, as
## indices into `mass`, in order of mass.
.peakPairs <- function(mass, height, relativeTo) {
    o <- order(mass)
    n <- length(o)
    if (n < 2L)
        return(list(from = integer(), to = integer()))
    if (relativeTo == "previous")
        return(list(from = o[-n], to = o[-1L]))
    if (relativeTo == "highest") {
        top <- which.max(height[o])
        rest <- seq_len(n)[-top]
        return(list(from = o[pmin(rest, top)], to = o[pmax(rest, top)]))
    }
    list(from = o[rep(seq_len(n - 1L), (n - 1L):1L)],
        to = o[sequence((n - 1L):1L, 2:n)])
}
