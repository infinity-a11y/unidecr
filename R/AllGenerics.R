## Generics defined by unidecr.

#' @rdname deconvolute
#'
#' @importFrom methods setGeneric
#'
#' @export
setGeneric("deconvolute", function(object, param, ...)
    standardGeneric("deconvolute"))

#' @rdname UniDecResult
#'
#' @export
setGeneric("processedSpectra", function(object, ...)
    standardGeneric("processedSpectra"))

#' @rdname UniDecResult
#'
#' @export
setGeneric("massSpectra", function(object, ...)
    standardGeneric("massSpectra"))

#' @rdname UniDecResult
#'
#' @export
setGeneric("massPeaks", function(object, ...)
    standardGeneric("massPeaks"))

#' @rdname UniDecResult
#'
#' @export
setGeneric("uniScore", function(object, ...)
    standardGeneric("uniScore"))

#' @rdname UniDecResult
#'
#' @export
setGeneric("rSquared", function(object, ...)
    standardGeneric("rSquared"))

#' @rdname UniDecResult
#'
#' @export
setGeneric("param", function(object, ...)
    standardGeneric("param"))

#' @rdname preprocessUniDec
#'
#' @export
setGeneric("preprocessUniDec", function(object, param, ...)
    standardGeneric("preprocessUniDec"))

#' @rdname matchSpecies
#'
#' @export
setGeneric("matchSpecies", function(object, species, tolerance, ...)
    standardGeneric("matchSpecies"),
    signature = "object")

#' @rdname matchShifts
#'
#' @export
setGeneric("matchShifts", function(object, shifts, tolerance, ...)
    standardGeneric("matchShifts"),
    signature = "object")

#' @rdname suggestPeakWidth
#'
#' @export
setGeneric("suggestPeakWidth", function(object, param, ...)
    standardGeneric("suggestPeakWidth"))
