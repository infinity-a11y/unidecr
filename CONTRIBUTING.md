# Contributing to unidecr

## Commits

Use [Conventional Commits](https://www.conventionalcommits.org/):
`type(scope): summary`, e.g. `feat: add spectrum import`,
`fix(src): handle empty input`, `docs: update vignette`. Common types:
`feat`, `fix`, `docs`, `test`, `build`, `refactor`, `chore`.

## Pull requests

- All changes go through a pull request and need review before merge.
- `R CMD check`, `BiocCheck::BiocCheckGitClone()` and
  `` BiocCheck::BiocCheck(`new-package` = TRUE) `` must pass without
  errors or warnings; justify any remaining notes in the PR.
- Bump the patch version in `DESCRIPTION` and add a `NEWS.md` entry.

## Provenance disclosure

Following the Bioconductor [AI policy and third-party
code](https://contributions.bioconductor.org/ai-policy-third-party.html)
guidelines, disclose any non-trivial content that you did not write
yourself, both in the PR description and as commit trailers:

    Assisted-by: Claude
    Code copied from: UniDec <tag>

Cite the provenance in the code itself, and make sure the contributed
code can be redistributed under GPL-3. Files under `src/unidec/` are
changed only by `tools/sync_unidec.R`, never by hand.

## Style

Follow the [RforMassSpectrometry coding
style](https://rformassspectrometry.github.io/RforMassSpectrometry/articles/RforMassSpectrometry.html#coding-style),
which builds on the Bioconductor style guide:

- camelCase function names, no dots in names
- 4-space indentation, no tabs
- lines shorter than 80 characters
- `##` for comments, `#'` for roxygen
