# Vendored UniDec sources

This directory holds a subset of the C sources of UniDec
(<https://github.com/michaelmarty/UniDec>, directory `unidec/src/`).
The release tag, commit and SHA-256 sum of every file are recorded in
`UPSTREAM`; the upstream license is in `LICENSE`.

**Do not edit files here by hand.** This directory is managed only by
`tools/sync_unidec.R`, which copies a fixed file list from one tagged
UniDec release. `Rscript tools/sync_unidec.R --check` verifies that the
files still match `UPSTREAM`. Changes to UniDec belong upstream.

The files here remain under UniDec's original copyright and license
(modified BSD with a citation clause; see `LICENSE`).

Not yet compiled: R only builds sources in `src/` itself unless
`src/Makevars` lists them, and these files still need upstream changes
before they can be built into the package (see `tools/README.md`).
