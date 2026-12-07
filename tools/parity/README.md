# Parity references

`make_references.py` runs Python UniDec on a few example spectra and
writes the results to `tests/testthat/ref/`. The R test
`tests/testthat/test-parity.R` compares unidecr against these files.
Python is needed only on the machine that creates the references, never
in CI and never by users of the package (D-012).

## When to run it

- After `tools/sync_unidec.R` pins a new UniDec tag.
- When a spectrum or an output is added to the script.

Commit the changed files under `tests/testthat/ref/` together with the
tag change, so the references always match `src/unidec/UPSTREAM`.

## How to run it

From the repository root:

```sh
python3 -m venv .venv-parity
.venv-parity/bin/pip install "unidec==9.0.2"   # version of the UPSTREAM tag
.venv-parity/bin/python tools/parity/make_references.py
```

The script stops if the installed UniDec is not the release of the
pinned tag, or if the C sources inside it differ from the checksums in
`src/unidec/UPSTREAM`. Reruns on the same machine give byte-identical
files.

On Linux, UniDec's prebuilt engine (`unideclinux`) needs the FFTW and
HDF5 runtime libraries (Debian/Ubuntu: `libfftw3-dev libhdf5-dev`).

## What it writes

One folder per spectrum, from UniDec's bundled "Example Data" (Modified
BSD license, see `src/unidec/LICENSE`), each run with the configuration
UniDec ships for it:

| File | Content |
|------|---------|
| `config.dat` | configuration exactly as passed to the UniDec core |
| `input_raw.txt.gz` | spectrum as loaded (m/z, intensity), 17 significant digits |
| `input_processed.txt.gz` | spectrum after UniDec preprocessing, 17 significant digits |
| `engine_input.txt.gz` | exact float32 input the C core read |
| `mass.txt.gz` | deconvolved mass distribution (core output) |
| `fit.txt.gz` | fitted spectrum on the processed m/z grid |
| `peaks.tsv` | picked peaks with DScore components |
| `summary.dcf` | R squared, UniScore, number of peaks, input checksum, conditioning (`MassSensitivity`, `FitSensitivity`) |

`PROVENANCE` records the tag, Python UniDec version, engine checksum
and platform.

Three steps are stored separately (preprocessing, core, peaks), so a
mismatch can be traced to the step that caused it.

### Preprocessing variants (`--prep`)

The example spectra leave most preprocessing settings off. To test the
other steps, `make_references.py --prep` reruns UniDec's preprocessing
on GroEL with one setting switched on at a time (smoothing, detector
efficiency, smash, each linflag mode, each background subtype, data
reduction, threshold) and once with several combined. Each variant
gets a folder in `tests/testthat/ref/prep/` with `config.dat`,
`input_processed.txt.gz` (17 significant digits) and `variant.dcf`
(the base spectrum and the changed settings). `ref/prep/PROVENANCE`
records the versions. This run needs only the installed Python UniDec,
not the engine checksums, so it also works while `src/unidec/` is
pinned to a development commit.

### Exact core input and tolerances (D-013)

Python UniDec writes the processed spectrum to a text file with six
decimals, and the C core reads it back into single-precision floats
(`strtof`). So the core never sees `input_processed` itself.
`engine_input.txt.gz` holds the values it does see, read with the C
library's `strtof` and written with 9 significant digits, which
reproduces float32 values exactly in C and in R. The core test feeds
this file to unidecr's core.

Some spectra are ill-conditioned: 50 to 100 iterations amplify tiny
input changes. The script measures this by rerunning the core with
every nonzero intensity moved by one float32 step (three fixed seeds)
and stores the largest relative change of the mass distribution and the
fit in `summary.dcf`. A different compiler, FFTW plan or platform
rounds differently, which has the same effect, so the core tolerance is
`max(1e-3, 5 * sensitivity)` (see `.coreTolerance()` in
`tests/testthat/helper-parity.R`).

| Spectrum | Mass sensitivity | Core tolerance | Experimental build |
|----------|------------------|----------------|--------------------|
| GroEL | 2.7e-7 | 1e-3 | 1.4e-7 |
| BSA | 1.4e-3 | 7.2e-3 | 9.4e-4 |
| POPC nanodisc | 3.4e-3 | 1.7e-2 | 2.9e-3 |

The last column is the mass-distribution difference of an R build of
the core (v.9.0.2 plus the upstream fork patches, Linux, gcc 13) on
`engine_input`, 2 December 2026. In UniDec 9.0.2,
preprocessing, peak picking and DScore run in Python; only the
deconvolution runs in the C core.
