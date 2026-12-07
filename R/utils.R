## Small internal helpers shared by several files.

## A number as UniDec writes it in a configuration file: decimal or
## scientific notation, optionally signed.
.NUMBER_REGEX <- "^[+-]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][+-]?[0-9]+)?$"

.NON_FINITE <- c("inf", "+inf", "-inf", "infinity", "+infinity",
    "-infinity", "nan")

## Convert to numeric without coercion warnings. Numbers and logicals are
## converted; strings only if they spell a number, infinity or NaN (in
## any case, as Python writes them); everything else becomes NA. Keeps
## the length of `v`.
.asNumber <- function(v) {
    if (is.numeric(v) || is.logical(v))
        return(as.numeric(v))
    out <- rep(NA_real_, length(v))
    if (!is.character(v))
        return(out)
    v <- trimws(v)
    ok <- !is.na(v) &
        (grepl(.NUMBER_REGEX, v) | tolower(v) %in% .NON_FINITE)
    out[ok] <- as.numeric(v[ok])
    out
}
