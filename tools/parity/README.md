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
| `input_raw.txt.gz` | spectrum as loaded (m/z, intensity) |
| `input_processed.txt.gz` | spectrum after UniDec preprocessing |
| `mass.txt.gz` | deconvolved mass distribution (core output) |
| `fit.txt.gz` | fitted spectrum on the processed m/z grid |
| `peaks.tsv` | picked peaks with DScore components |
| `summary.dcf` | R squared, UniScore, number of peaks, input checksum |

`PROVENANCE` records the tag, Python UniDec version, engine checksum
and platform.

Three steps are stored separately (preprocessing, core, peaks), so a
mismatch can be traced to the step that caused it. In UniDec 9.0.2,
preprocessing, peak picking and DScore run in Python; only the
deconvolution runs in the C core.
