# CLAUDE.md

## Purpose

`unidecr`: Bioconductor / RforMassSpectrometry package
wrapping UniDec's C core (Marty et al., Anal. Chem. 2015) through Rcpp.

## Architecture

- Rcpp wrapper code in `src/*.cpp`; R API in `R/`.
- UniDec C sources vendored in `src/unidec/`, managed only by
  `tools/sync_unidec.R` (pinned tag, provenance recorded). Never edit
  them by hand.
- `src/unidec/` may be pinned by hand to a development commit of
  UniDec; re-pin to the first public release tag that contains its
  changes.
- Until then, the pinned files may carry small local changes that are
  also proposed upstream or already made there.
  `src/unidec/UPSTREAM` describes them.
- No git submodules. No binaries in the repository.
- Parity with Python UniDec: references in
  `tests/testthat/ref/` come only from `tools/parity/make_references.py`,
  run by hand; regenerate them with every tag change. Python is never a
  CI dependency.
- After changing `// [[Rcpp::export]]` functions run
  `Rcpp::compileAttributes()`, then `roxygen2::roxygenise()`.
- Branches: until Bioconductor accepts the package, `main` takes only
  review fixes. Features branch from `next` and are merged into `next`;
  leave `Version` in `DESCRIPTION` unchanged there. Merge `main` into
  `next` after every fix.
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
- Commits use the repo-local GitHub noreply identity. The
  author is always the developer: no `--author`, no `Co-Authored-By`
  trailers; AI help is disclosed only by the trailer.

## Public text

The repository is public. Everything in it, and every
commit message, branch name, PR title and PR body, contains technical
content only:

- No personal names, and no notes on collaborations, approvals,
  meetings, people's availability, employers, private repositories or
  other organisational arrangements. Write "the maintainer" or
  "upstream" where a role is needed.
- Exception: legally required or standard attribution, i.e. UniDec's
  copyright holders as `cph` in `Authors@R`, `inst/COPYRIGHTS`, license
  texts, citations of UniDec, and the package maintainer in
  `Authors@R`, `inst/CITATION` and the vignette header.
- Vendored upstream files in `src/unidec/` and UniDec's example data
  are copied unchanged, whatever they contain.

## Licensing

- Package: GPL-3.
- UniDec code keeps its own license; its clause 4 requires stating
  that UniDec is used and passing on its citation request.
- UniDec's copyright holders are listed as `cph` in `Authors@R` and in
  `inst/COPYRIGHTS`; keep both in step with `src/unidec/LICENSE`.

## Decisions

The log of technical decisions, DECISIONS.md, is not part of the
repository. A local copy in the package root is ignored by git. If it is
there, read it before changing architecture, dependencies, license or
repository layout; if it is not, ask for it. Never commit it, and do not
cite its D-numbers in code, documentation, commits or pull requests:
give the technical reason instead. Never edit an existing entry; propose
a new entry instead and ask the user.

## Open items

- Public UniDec release tag to pin, replacing the development
  pin; not a release blocker.
