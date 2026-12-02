# tools/

Developer tooling. Excluded from the built package via `.Rbuildignore`.

## sync_unidec.R (planned, not yet written)

A script that will:

1. Download a pinned, tagged UniDec release (no git submodules).
2. Copy only the required C sources and headers into `src/unidec/`.
3. Record the upstream tag, commit hash and file checksums in a
   provenance file next to the sources.
4. Refuse to run if `src/unidec/` contains local modifications.

It is the only supported way to change the contents of `src/unidec/`.
