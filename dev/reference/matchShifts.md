# Match mass differences to known shifts

`matchShifts()` explains the distances between peaks. It takes the mass
differences between pairs of peaks and looks them up in a table of known
mass shifts, such as adducts, lipids or drugs. The mass of the molecule
itself need not be known; if it is, use
[`matchSpecies()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchSpecies.md).

`shifts` should hold only the shifts that make sense for the sample,
because a long list explains almost every difference by chance. UniDec's
own table of 273 common masses and shifts (buffers, cofactors,
detergents, ions, lipids, protein modifications and glycans) is included
as an example file to select from, see the examples. It has the columns
name, mass and type, without a header. Some of its masses are rounded,
so check those that matter for the analysis.

Differences are taken from the lighter to the heavier peak, so they are
never negative. For a loss, give its mass as a positive number.

## Usage

``` r
matchShifts(object, shifts, tolerance, ...)

# S4 method for class 'numeric'
matchShifts(
  object,
  shifts,
  tolerance,
  relativeTo = c("previous", "all"),
  combine = TRUE,
  prefer = c("closest", "fewest", "listed"),
  ...
)

# S4 method for class 'UniDecResult'
matchShifts(
  object,
  shifts,
  tolerance,
  relativeTo = c("previous", "highest", "all"),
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

- shifts:

  `data.frame` of mass shifts with the columns `name`, `mass` (in Da)
  and, optionally, `min` and `max`, the smallest and largest number of
  times the shift can occur between two peaks (default 0 and 1), as for
  `species` in
  [`matchSpecies()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchSpecies.md).

- tolerance:

  `numeric(1)`, the largest accepted error of a difference in Da. A
  match must be closer than this. Both peaks contribute to the error, by
  up to one mass bin together.

- ...:

  not used; a further argument gives a warning.

- relativeTo:

  `character(1)`, the pairs of peaks to compare: `"previous"` (default),
  each peak with the next lighter peak; `"highest"`, each peak with the
  highest peak of its spectrum (only for a `UniDecResult`); `"all"`,
  every pair of peaks.

- combine:

  `logical(1)`, also consider sums of different shifts (default `TRUE`).

- prefer:

  `character(1)`, which shift gives the label if several lie within the
  tolerance: `"closest"` (default), `"fewest"` or `"listed"`, as in
  [`matchSpecies()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchSpecies.md).

## Value

A `DataFrame` with one row per pair of peaks: for a `UniDecResult` the
`spectrumIndex`; the mass of the lighter (`massFrom`) and heavier peak
(`massTo`); their `difference`; the label of the `shift` (`NA` without a
match); its mass (`shiftMass`; without a match, of the closest shift);
the difference minus this mass (`shiftError`); the number of shifts
within the tolerance (`nMatches`); and the integer matrix `counts` with
the number of times each shift occurs. With `relativeTo = "all"`, only
pairs with a match are returned.

## See also

[`matchSpecies()`](https://infinity-a11y.github.io/unidecr/dev/reference/matchSpecies.md)

## Examples

``` r
shifts <- data.frame(name = c("Na", "lipid"), mass = c(21.98, 760.08),
    max = c(3, 2))
matchShifts(c(50000, 50760, 50782, 51000), shifts, tolerance = 5)
#> DataFrame with 3 rows and 8 columns
#>    massFrom    massTo difference       shift shiftMass shiftError  nMatches
#>   <numeric> <numeric>  <numeric> <character> <numeric>  <numeric> <integer>
#> 1     50000     50760        760       lipid    760.08      -0.08         1
#> 2     50760     50782         22          Na     21.98       0.02         1
#> 3     50782     51000        218          NA     65.94     152.06         0
#>     counts
#>   <matrix>
#> 1      0:1
#> 2      1:0
#> 3    NA:NA

## Select shifts from UniDec's table.
file <- system.file("extdata", "mass_table.csv", package = "unidecr")
tab <- read.csv(file, header = FALSE,
    col.names = c("name", "mass", "type"))
table(tab$type)
#> 
#>    Buffer  Cofactor Detergent     Glyco       Ion     Lipid  N-Glycan  O-Glycan 
#>         3         3        11         7         6         4       192        16 
#>       PTM 
#>        31 
matchShifts(c(50000, 50760, 50782), tab[tab$type == "Lipid", ],
    tolerance = 5)
#> DataFrame with 2 rows and 8 columns
#>    massFrom    massTo difference       shift shiftMass shiftError  nMatches
#>   <numeric> <numeric>  <numeric> <character> <numeric>  <numeric> <integer>
#> 1     50000     50760        760        POPC   760.076     -0.076         1
#> 2     50760     50782         22          NA   386.600   -364.600         0
#>         counts
#>       <matrix>
#> 1    0:0:1:...
#> 2 NA:NA:NA:...
```
