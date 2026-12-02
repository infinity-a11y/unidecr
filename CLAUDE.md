# CLAUDE.md

## Purpose

`unidecr` (working name): Bioconductor / RforMassSpectrometry package
wrapping UniDec's C core (Marty et al., Anal. Chem. 2015) through Rcpp.

## Architecture

- Rcpp wrapper code in `src/*.cpp`; R API in `R/`.
- UniDec C sources vendored in `src/unidec/`, managed only by
  `tools/sync_unidec.R` (pinned tag, provenance recorded). Never edit
  them by hand.
- No git submodules. No binaries in the repository.
- Parity with Python UniDec (D-012): references in
  `tests/testthat/ref/` come only from `tools/parity/make_references.py`,
  run by hand; regenerate them with every tag change. Python is never a
  CI dependency.
- After changing `// [[Rcpp::export]]` functions run
  `Rcpp::compileAttributes()`, then `roxygen2::roxygenise()`.
- Function map with status per function: `dev/function-map.md`
  (Mermaid). Update a function's status there when it lands.
- Must pass R CMD check, `BiocCheckGitClone()` and
  `BiocCheck(\`new-package\` = TRUE)` on R-devel / Bioc devel.

## Style

- camelCase public functions; no dots in names; `.name` for internals
- 4-space indentation, lines < 80 characters
- `##` for comments, `#'` for roxygen
- Commits: Conventional Commits with trailer `Assisted-by: Claude`;
  copied code also gets `Code copied from: UniDec <tag>`.
- Commits use the repo-local GitHub noreply identity (D-008). The
  author is always the developer: no `--author`, no `Co-Authored-By`
  trailers; AI help is disclosed only by the trailer.

## Licensing

- Package: GPL-3.
- UniDec code keeps its own license; check its clause 4 for
  compatibility and attribution obligations before vendoring.
- Add UniDec copyright holders as `cph` in `Authors@R` when sources
  are vendored; confirm the list first. Placeholder (kept here because
  `##` comments inside `Authors@R` break roxygen2):

  ```
  person("Michael T.", "Marty", role = "cph",
      comment = c(ORCID = "0000-0001-8115-1772"))
  ```

## Decisions

DECISIONS.md is the canonical log. Read it before changing
architecture, dependencies, license or repository layout. Never edit an
existing entry; propose a new entry instead and ask the user.

## Open items

- Final package name.
- UniDec release tag to pin.
- fftw3f availability on Bioconductor builders (ask bioc-devel).
