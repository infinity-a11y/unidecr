# Parity references

`make_references.py` runs Python UniDec on a few example spectra and
writes the results to `tests/testthat/ref/`. The R test
`tests/testthat/test-parity.R` compares unidecr against these files.
Python is needed only on the machine that creates the references, never
in CI and never by users of the package.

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

### The corrected core (`--engine`)

UniDec 9.0.0 to 9.0.2 keeps the running sums of the point smoothing in
single precision, so the rounding error of a tall peak changes the weak
signals at higher m/z. `src/unidec/` does not have this error, so the
references come from UniDec 9.0.2 with only this step corrected:
`point-smoothing-double.patch`, for the C sources inside the Python
package. Everything else is the released Python UniDec. To build the
program and use it (Linux, with the FFTW and HDF5 development files):

```sh
cp -r .venv-parity/lib/python3*/site-packages/unidec /tmp/unidec
patch -d /tmp -p1 < tools/parity/point-smoothing-double.patch
cd /tmp/unidec/src
gcc -O3 -fopenmp -I/usr/include/hdf5/serial \
    $(ls *.c) -o /tmp/unidec-fixed \
    -lhdf5_serial -lhdf5_serial_hl -lfftw3f -lfftw3 -lm
cd -
.venv-parity/bin/python tools/parity/make_references.py \
    --engine /tmp/unidec-fixed
```

Then run `--match`, and `--quantify --engine /tmp/unidec-fixed`. The
same build without the patch reproduces the mass distributions of the
released program exactly (all five spectra). The patch changes them by
at most 1.1 % of the highest peak (ADH; BSA 0.25 %, POPC nanodisc
0.34 %, GroEL HCD below 0.001 %, GroEL 0). Drop the patch when the
pinned release contains the correction.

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
| `peaks.tsv` | picked peaks with FWHM, DScore and its four components |
| `peakparams.tsv` | average charge, centroid, spread between charge states and areas of the peaks, as in UniDec's peak export |
| `massgrid.txt.gz`, `mzgrid.txt.gz` | GroEL only: intensity per mass or m/z (rows) and charge state (columns) |
| `summary.dcf` | R squared, UniScore, number of peaks, input checksum, conditioning (`MassSensitivity`, `FitSensitivity`, `DecimalsSensitivity`) |

`PROVENANCE` records the tag, Python UniDec version, engine checksum
and platform.

Three steps are stored separately (preprocessing, core, peaks), so a
mismatch can be traced to the step that caused it.

The spectra are GroEL, GroEL HCD, BSA, ADH and POPC nanodiscs. Between
them they use background subtypes 0 and 2, Gaussian smoothing,
linearisation (linflag 3), rawflag 0 and 1, and spectra with one to 48
peaks.

### Peaks and scores

Python UniDec picks and scores peaks in Python (`pick_peaks()`,
`dscore()`), so unidecr ports those steps to R. The parity test checks
them three times. Peak picking and FWHM on the reference mass
distribution must match exactly. From the exact input of the core, the
peaks and scores of all spectra must match to 5e-4. The whole pipeline
from the raw spectrum differs in one step: Python passes the processed
spectrum to the core with six decimals, unidecr at full precision. The
core amplifies this difference in some spectra. `DecimalsSensitivity` in
`summary.dcf` is the change of UniDec's own mass distribution when its
core gets the full precision. Below 1e-4 the test keeps the strict
tolerances. Above, it allows one mass bin for peak masses, 0.02 for
DScores, 0.05 for their components and 0.01 for the UniScore. The
largest UniScore difference is 0.005 (BSA), and UniDec's own UniScore
changes by the same amount without the rounding.

### Peak width and presets (`--settings`)

`make_references.py --settings` writes two small tables. It needs only
the installed Python UniDec.

- `peak_width.tsv`: UniDec's automatic peak width (`auto_peak_width()`)
  on the stored preprocessed spectra, with the width and the squared
  error of each of the three peak shapes. On ADH the curve fit fails in
  UniDec: all three shapes end as a flat line at zero, and the reported
  width of 63 has no meaning. unidecr repeats a poor fit in a narrower
  window and finds 21.1 there, as UniDec's own fit function does. For
  some other fits, GroEL HCD among them, UniDec's search stops at the
  limit of zero background, short of the best fit. unidecr finds a fit
  with an equal or smaller error, so its width on GroEL HCD is 0.5 %
  larger.
- `presets.tsv`: the keywords set by UniDec's presets.

### Peak values (`--params`)

`peakparams.tsv` holds the values of UniDec's peak export
(`export_params()`) that `massPeaks()` returns too, with three areas:
`area` over the automatic integration range (the peak window on either
side), `areaRange` over -20 to +10 mass bins and `areaSum` scaled to a
sum of 100 (`peaknorm` 2). `make_references.py --params` writes only
these files and the GroEL grids. It needs only the installed Python UniDec, and stops if the
run does not reproduce the committed mass distribution. The test
compares areas and centroids on the reference mass distribution, and all
values on the GroEL grids; there they must match exactly. It then
compares all values on the whole pipeline. The spread between charge
states is computed from the mass bin in which each charge state is
highest, so rounding can move it when two bins are nearly equal (GroEL
at charge 72: 0.1 % apart). The test allows one mass bin with the
same input and three where the rounding to six decimals matters.

UniDec 9.0.2 writes an integration range that is not set as -1 for both
bounds and then reads it back as a range of zero width, which gives
areas of 0 (as in the shipped BSA configuration). unidecr reads it as
not set, as later versions of UniDec do, so the references are made with
the range set explicitly.

### Preprocessing variants (`--prep`)

The example spectra leave most preprocessing settings off. To test the
other steps, `make_references.py --prep` reruns UniDec's preprocessing
on GroEL with one setting switched on at a time (smoothing, detector
efficiency, smash, each linflag mode, each background subtype, data
reduction, threshold, peak detection by a negative reductionpercent)
and once with several combined. Each variant
gets a folder in `tests/testthat/ref/prep/` with `config.dat`,
`input_processed.txt.gz` (17 significant digits) and `variant.dcf`
(the base spectrum and the changed settings). `ref/prep/PROVENANCE`
records the versions. This run needs only the installed Python UniDec,
not the engine checksums, so it also works while `src/unidec/` is
pinned to a development commit.

### Species matching (`--match`)

`make_references.py --match` runs UniDec's matching of peak masses to
oligomers (`make_all_matches()`, `make_isolated_match()`, `match()` and
the count of alternatives, `get_alts()`) on the peak masses in
`peaks.tsv`, on the differences between neighbouring peaks, and on a
short list with ties. Each case gets a folder in
`tests/testthat/ref/match/` with `case.dcf` (settings), `species.tsv`
(the oligomer table) and `matches.tsv` (17 significant digits). Run it
after the peak references change. It needs only the installed Python
UniDec, not the engine checksums.

The oligomer tables leave out UniDec's base offset, which unidecr does
not have (a building block with `min` and `max` of 1 replaces it).

### Comparison of samples (`--quantify`)

`make_references.py --quantify` compares samples with MetaUniDec,
UniDec's batch mode, for the test of `quantify()`. It reads the
references of the single spectra, so run it after they change. It needs
the installed Python UniDec and its engine. There are two cases in
`tests/testthat/ref/quantify/`:

- `masses`: MetaUniDec reads the stored mass distributions of ADH, BSA,
  GroEL HCD and the POPC nanodisc, which start and end at different
  masses. This tests the comparison alone, with every normalisation
  (`exnorm` 0 to 4), heights and local maxima in three windows, four sets
  of peak settings, and masses given by the user (`ultraextract`).
  unidecr must agree to single precision.
- `pipeline`: MetaUniDec deconvolves the stored core inputs of ADH, BSA
  and GroEL HCD with one configuration and compares the results. The
  tolerance covers the rounding of the core (see below). MetaUniDec's own
  preprocessing is left out: it runs in C and is not the Python
  preprocessing that unidecr ports.

| File | Content |
|------|---------|
| `config.dat` | configuration of the case |
| `peaks.tsv` | peaks on the summed mass distribution, for each set of peak settings: mass, height, FWHM and spread of the mass between samples (`errorreplicate`) |
| `heights.txt.gz` | height of each peak (`own` = 0) or given mass (`own` = 1) in every sample, for each way to read and normalise |
| `areas.txt.gz` | area of each peak in every sample within the peak window |

MetaUniDec's own "Area" extraction is another quantity, which
`quantify()` does not offer. The areas here come from the function of
UniDec's peak export (`integrate()`), applied to every sample.

### Exact core input and tolerances

Python UniDec writes the processed spectrum to a text file with six
decimals, and the C core reads it back into single-precision floats
(`strtof`). So the core never sees `input_processed` itself.
`engine_input.txt.gz` holds the values it does see, read with the C
library's `strtof` and written with 9 significant digits, which
reproduces float32 values exactly in C and in R. The core test feeds
this file to unidecr's core.

Up to 100 iterations could amplify tiny input changes. The script
measures this by rerunning the core with every nonzero intensity moved
by one float32 step (three fixed seeds) and stores the largest relative
change of the mass distribution and the fit in `summary.dcf`. A
different compiler or platform rounds differently, which has the same
effect, so the core tolerance is `max(1e-3, 5 * sensitivity)` (see
`.coreTolerance()` in `tests/testthat/helper-parity.R`).

| Spectrum | Mass sensitivity | Released core | Six decimals |
|----------|------------------|---------------|--------------|
| GroEL | 2.7e-7 | 2.7e-7 | 6.9e-5 |
| BSA | 6.5e-7 | 1.4e-3 | 2.1e-2 |
| POPC nanodisc | 2.4e-6 | 3.4e-3 | 6.0e-3 |
| ADH | 3.8e-7 | 8.0e-4 | 1.9e-4 |
| GroEL HCD | 2.2e-7 | 1.1e-5 | 1.6e-4 |

The third column is the sensitivity of the released core of 9.0.2: most
of it came from the rounding error in the point smoothing. The last
column is `DecimalsSensitivity`. In UniDec 9.0.2,
preprocessing, peak picking and DScore run in Python; only the
deconvolution runs in the C core.
