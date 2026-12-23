## Parity of the species matching with Python UniDec's Mass and Oligomer
## Tools, on the peak masses of the reference spectra (D-012).

for (nm in .parityMatchCases()) {
    test_that(paste("species matching equals Python UniDec:", nm), {
        ref <- .readMatchCase(nm)
        cand <- unidecr:::.massCombinations(ref$species, !ref$isolated,
            "species")
        expect_identical(length(cand$mass), ref$combinations)
        m <- matchSpecies(ref$matches$mass, ref$species,
            tolerance = ref$tolerance, combine = !ref$isolated)
        expect_equal(m$matchMass, ref$matches$matchMass,
            tolerance = 1e-12)
        expect_equal(m$matchError, ref$matches$matchError,
            tolerance = 1e-9)
        expect_identical(m$nMatches, ref$matches$nMatches)
        hit <- ref$matches$nMatches > 0L
        expect_identical(is.na(m$species), !hit)
        expect_identical(unname(m$counts[hit, , drop = FALSE]),
            unname(ref$counts[hit, , drop = FALSE]))
    })
}

test_that("matchShifts() compares the same differences as UniDec", {
    ref <- .readMatchCase("popc_shifts")
    mass <- .readParityRef("popc_nanodisc")$peaks$mass
    m <- matchShifts(mass, ref$species, tolerance = ref$tolerance)
    expect_equal(m$difference, ref$matches$mass, tolerance = 1e-12)
    expect_equal(m$shiftError, ref$matches$matchError, tolerance = 1e-9)
    expect_identical(m$nMatches, ref$matches$nMatches)
})
