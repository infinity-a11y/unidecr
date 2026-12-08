## Compact storage of the charge state grids in a UniDecResult.
##
## UniDec's core computes the grids in single precision, so they are
## stored as 4-byte little-endian floats, gzip-compressed with base R's
## memCompress(). This is lossless: a grid whose values are not all
## single-precision numbers is stored as 8-byte doubles instead. Code
## that reads grids from a result calls .unpackGrid().

## Pack a numeric matrix. An empty matrix stays as it is.
.packGrid <- function(m) {
    if (!length(m))
        return(m)
    v <- as.vector(m)
    size <- 4L
    b <- writeBin(v, raw(), size = size, endian = "little")
    if (!identical(readBin(b, "double", n = length(v), size = size,
        endian = "little"), v)) {
        size <- 8L
        b <- writeBin(v, raw(), size = size, endian = "little")
    }
    structure(memCompress(b, "gzip"), gridDim = dim(m), gridSize = size)
}

## Unpack a grid packed by .packGrid(); a matrix is returned unchanged.
.unpackGrid <- function(g) {
    if (!is.raw(g))
        return(g)
    d <- attr(g, "gridDim")
    v <- readBin(memDecompress(as.vector(g), "gzip"), "double",
        n = prod(d), size = attr(g, "gridSize"), endian = "little")
    matrix(v, nrow = d[1L], ncol = d[2L])
}

## Grid dimensions without unpacking.
.gridDim <- function(g) {
    if (is.raw(g)) attr(g, "gridDim") else dim(g)
}
