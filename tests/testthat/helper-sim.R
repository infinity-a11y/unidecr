## A simulated spectrum: a protein of `mass` Da with charges 10 to 20.
.simSpectrum <- function(mass = 20000, from = 900, to = 2200) {
    mz <- seq(from, to, by = 0.5)
    centres <- (mass + 10:20 * 1.007276467) / 10:20
    int <- rowSums(vapply(centres, function(m)
        exp(-(mz - m)^2 / (2 * 1.5^2)), numeric(length(mz))))
    cbind(mz = mz, intensity = int)
}
.simParam <- function(...)
    UniDecParam(chargeRange = c(5, 30), massRange = c(10000, 30000), ...)

.simSpectra <- function(masses = c(20000, 18000)) {
    sd <- S4Vectors::DataFrame(msLevel = rep(1L, length(masses)),
        rtime = seq_along(masses) * 10)
    pk <- lapply(masses, .simSpectrum)
    sd$mz <- lapply(pk, function(p) p[, "mz"])
    sd$intensity <- lapply(pk, function(p) p[, "intensity"])
    Spectra::Spectra(sd)
}

