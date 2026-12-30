# tools/

Developer tooling. Excluded from the built package via `.Rbuildignore`.

## sync_unidec.R

The only supported way to change the contents of `src/unidec/`.
Run it from the package root:

```sh
Rscript tools/sync_unidec.R v.9.0.2   # vendor one UniDec release tag
Rscript tools/sync_unidec.R --check   # files still match src/unidec/UPSTREAM?
```

What it does:

1. Refuses to run if `src/unidec/` differs from what the last sync wrote
   (edited, added or missing files, compared by SHA-256).
2. Checks that the argument is a release tag (not a branch), then makes
   a shallow, sparse git clone of only `unidec/src/` and `LICENSE` at
   that tag.
3. Copies the fixed file list `UNIDEC_FILES` plus the upstream
   `LICENSE`, removes anything else (except `README.md` and `UPSTREAM`),
   and rejects files above Bioconductor's 5 MB limit.
4. Writes `src/unidec/UPSTREAM`: repository, tag, commit, date and the
   SHA-256 sum of every file.

Commit the result with the trailer `Code copied from: UniDec <tag>`.
Needs git >= 2.27 and R >= 4.5 (or the digest package for SHA-256).

### The file list

`UNIDEC_FILES` is the link closure of the conventional 1D engine: the
objects needed to resolve `SetDefaultConfig()`, `InitInputs()`,
`PostImport()`, `SetupZtab()` and `run_unidec_core()` (all in
`udmain.c`), plus the headers they include. At v.9.0.2 these are 9
`.c` files and their headers (about 270 kB with the license). They
compile and link as a shared library against FFTW, HDF5 and OpenMP
(checked with gcc 13 on Linux, no undefined symbols).

Excluded on purpose: `UniDec.c` (command-line `main()`), the IM, CD,
MetaUniDec and UniChrom modules, `UD_charge` and `UD_conv` (later
scope), build scripts, the prebuilt `libunideclib.so`, and
`rcpp_unidec.cpp` (UniDec's demo bindings; our wrappers live in
`src/*.cpp`). `udinterface.cpp`/`.hpp` are excluded too because they do
not compile as released (see below); our own bridge in `src/` will
reproduce their call path.

### Development pin

The release tags up to v.9.0.2 cannot be built inside R (see below).
The changes that fix this (`udcompat.h` with `-DUNIDEC_R`, and
`-DUNIDEC_NO_HDF5`) are not in a public release yet, so `src/unidec/`
currently holds a development commit of UniDec, copied by hand and
recorded in `UPSTREAM` with `Mode: manual` and SHA-256 sums. Syncing a
tag over it needs `--force`; `--check` works as before and still runs
in CI. Releases and the Bioconductor submission may ship this pin.
The files also carry two local changes, the build flag
`-DUNIDEC_NO_FFTW`, which is proposed upstream, and double precision in
the point smoothing, which later development versions have too (see
`UPSTREAM`).
Once a public release tag contains these changes, `src/unidec/` is
synced from it again and the parity references are regenerated.

### What blocked building the vendored core (v.9.0.2)

These need upstream changes, not local patches:

- **HDF5 is a hard dependency.** `udstruct.h` and `udmain.h` include
  `hdf5.h`, and `udio.c`/`udmain.c` call `h5io.c` for file I/O. The
  in-memory path used from R never needs it, but the code cannot be
  compiled or linked without libhdf5. Upstream PR: a `UNIDEC_NO_HDF5`
  build flag that drops `h5io` and the HDF5 includes.
- **Process-terminating calls.** About 80 `exit()` calls plus
  `printf`/`puts`/`putchar` and `stderr` in the vendored files. R CMD
  check warns about these, and an `exit()` would kill the user's R
  session. Upstream PR: the `UD_PRINT`/`UD_ABORT` shim under
  `-DUNIDEC_R`.
- **`udinterface.cpp` does not compile.** It declares
  `run_unidec_core()` with four arguments and calls it with five, and
  it includes `<Rcpp.h>` although it needs nothing from Rcpp. Both are
  still present on UniDec master (2026-11-26). Upstream PR: fix the
  call and drop the include, so the file can be vendored unchanged.
- **OpenMP.** The core uses `#pragma omp`; `src/Makevars` will need
  `$(SHLIB_OPENMP_CFLAGS)`. macOS clang has no OpenMP by default; the
  core also builds and links serially without it (checked). Ours to
  handle, no upstream change needed.

Until these land, `src/Makevars` does not compile `src/unidec/`; R
only builds sources in subdirectories that `Makevars` lists.
