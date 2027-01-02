# Match masses to expected species

`matchSpecies()` names the peaks of a deconvolved spectrum. Given the
building blocks that are expected in the sample (for example a subunit
and a ligand), each with its mass and the possible number of copies, it
computes the mass of every combination and assigns to each peak a
combination that lies within the tolerance, by default the one with the
closest mass. This is the matching of UniDec's *Mass and Oligomer
Tools*.

For a
[UniDecResult](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md),
the matches are stored in the result and
[`massPeaks()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
returns them as further columns. Matching again replaces them;
`pickPeaks()` drops them, because the peaks change. For a `numeric`
vector of masses, `matchSpecies()` returns a table.

## Usage

``` r
matchSpecies(object, species, tolerance, ...)

# S4 method for class 'numeric'
matchSpecies(
  object,
  species,
  tolerance,
  ppm = 0,
  combine = TRUE,
  prefer = c("closest", "fewest", "listed"),
  candidates = c("best", "all"),
  ...
)

# S4 method for class 'UniDecResult'
matchSpecies(
  object,
  species,
  tolerance,
  ppm = 0,
  combine = TRUE,
  prefer = c("closest", "fewest", "listed"),
  ...
)
```

## Arguments

- object:

  a
  [UniDecResult](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md),
  or a `numeric` vector of masses in Da.

- species:

  `data.frame` of building blocks, see below.

- tolerance:

  `numeric(1)`, the largest accepted difference between a peak and a
  species in Da. A match must be closer than this. It has no default,
  because it depends on the instrument, the mass bin size and the
  adducts that stay on the molecule.

- ...:

  not used; a further argument gives a warning.

- ppm:

  `numeric(1)`, a tolerance relative to the mass of the peak, in parts
  per million, added to `tolerance`. Default 0.

- combine:

  `logical(1)`, combine different building blocks (default `TRUE`) or
  take each one alone (`FALSE`).

- prefer:

  `character(1)`, which species gives the label if several lie within
  the tolerance: `"closest"` (default), `"fewest"` or `"listed"`, see
  *Ambiguous matches*.

- candidates:

  for `numeric` masses: `"best"` (default) for one row per mass with the
  preferred species, or `"all"` for one row per mass and species within
  the tolerance, the preferred one first.

## Value

For a `UniDecResult`, the same object with the matches. For `numeric`
masses, a `DataFrame` with the columns `mass` and those that
[`massPeaks()`](https://infinity-a11y.github.io/unidecr/dev/reference/UniDecResult.md)
shows after matching:

- `species`: the label, for example `"2 x A + L"`; `NA` without a match;

- `matchMass`, `matchError`, `matchPpm`: the mass of the species, and
  the mass of the peak minus this mass in Da and in ppm. As in UniDec,
  peaks without a match show the values of the closest species;

- `nMatches`: the number of species within the tolerance;

- `counts`: an integer matrix with the number of copies of each building
  block (one column per building block); `NA` without a match.

With `candidates = "all"`, a first column `index` gives the position of
the mass in `object`; masses without a match have no row.

## Building blocks

`species` is a `data.frame` (or `DataFrame`) with one row per building
block and the columns

- `name`: a unique name, used in the labels;

- `mass`: the mass of one copy in Da. Use average masses, as
  deconvolution of spectra without isotope resolution gives average
  masses;

- `min`, `max`: the smallest and largest number of copies. Without these
  columns, 0 and 1.

A part that is always present, such as a cofactor, is a building block
with `min` and `max` of 1; it takes the place of the base offset in
UniDec's oligomer table.

With `combine = TRUE`, all combinations of all building blocks are
considered (*mixed oligomers* in UniDec). With `combine = FALSE`, each
building block is taken alone (*isolated oligomers*), which also serves
for a list of complete species: one row per species, with `min` and
`max` of 1.

## Ambiguous matches

With many small building blocks, some combination fits almost every
mass. `nMatches` counts the combinations within the tolerance: a value
above 1 means that the mass alone does not decide between them. List
them with `candidates = "all"`.

`prefer` sets which of them gives the label:

- `"closest"` (default): the closest mass, as in UniDec;

- `"fewest"`: the smallest total number of copies, then the closest
  mass. Prefers simple explanations;

- `"listed"`: the order of the rows in `species`, with the preferred
  building blocks first. The combination with the fewest copies of the
  last building block wins, then with the fewest of the one before it,
  and so on.

For example, with a protein of 20,000 Da and ligands of 133 and 267 Da
(in this order), a peak at 20,266.2 Da fits the protein with two copies
of the first ligand (0.2 Da off) or one copy of the second (0.8 Da off).
`"closest"` and `"listed"` choose the first, `"fewest"` the second. The
rule never makes a match out of a combination outside the tolerance, and
it does not change `nMatches`.

## References

Marty MT, Baldwin AJ, Marklund EG, Hochberg GKA, Benesch JLP, Robinson
CV (2015). Bayesian deconvolution of mass and ion mobility spectra: from
binary interactions to polydisperse ensembles. *Analytical Chemistry*
87(8), 4370-4376.
[doi:10.1021/acs.analchem.5b00140](https://doi.org/10.1021/acs.analchem.5b00140)

## See also

[`matchShifts()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchShifts.md)
for differences between peaks.

## Examples

``` r
## A protein A of 20 kDa that forms dimers and binds up to 3 ligands.
species <- data.frame(name = c("A", "ligand"), mass = c(20000, 500),
    min = c(1, 0), max = c(2, 3))
m <- matchSpecies(c(20001, 41003, 30000), species, tolerance = 10)
m
#> DataFrame with 3 rows and 7 columns
#>        mass            species matchMass matchError    matchPpm  nMatches
#>   <numeric>        <character> <numeric>  <numeric>   <numeric> <integer>
#> 1     20001                  A     20000          1     50.0000         1
#> 2     41003 2 x A + 2 x ligand     41000          3     73.1707         1
#> 3     30000                 NA     21500       8500 395348.8372         0
#>     counts
#>   <matrix>
#> 1      1:0
#> 2      2:2
#> 3    NA:NA
m$counts
#>       A ligand
#> [1,]  1      0
#> [2,]  2      2
#> [3,] NA     NA

## Two ways to read one peak.
species <- data.frame(name = c("P", "L1", "L2"),
    mass = c(20000, 133, 267), min = c(1, 0, 0), max = c(1, 3, 3))
matchSpecies(20266.2, species, tolerance = 2, candidates = "all")
#> DataFrame with 2 rows and 8 columns
#>       index      mass     species matchMass matchError  matchPpm  nMatches
#>   <integer> <numeric> <character> <numeric>  <numeric> <numeric> <integer>
#> 1         1   20266.2  P + 2 x L1     20266        0.2   9.86875         2
#> 2         1   20266.2      P + L2     20267       -0.8 -39.47303         2
#>     counts
#>   <matrix>
#> 1    1:2:0
#> 2    1:0:1
matchSpecies(20266.2, species, tolerance = 2, prefer = "fewest")$species
#> [1] "P + L2"

## The same on a deconvolved spectrum.
mz <- seq(900, 2200, by = 0.5)
centres <- (20000 + 10:20 * 1.007276467) / 10:20
intensity <- rowSums(sapply(centres, function(m)
    exp(-(mz - m)^2 / (2 * 1.5^2))))
res <- deconvoluteUniDec(cbind(mz = mz, intensity = intensity),
    UniDecParam(chargeRange = c(5, 30), massRange = c(10000, 30000)))
protein <- data.frame(name = "protein", mass = 20000, max = 2)
res <- matchSpecies(res, protein, tolerance = 20)
massPeaks(res)[, c("mass", "species", "matchError", "nMatches")]
#> DataFrame with 1 row and 4 columns
#>        mass     species matchError  nMatches
#>   <numeric> <character>  <numeric> <integer>
#> 1     20000     protein          0         1
```
