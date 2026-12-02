#!/usr/bin/env python3
## Generate parity references for unidecr from Python UniDec.
##
## Run this by hand, never in CI. It runs Python UniDec (the release that
## matches the tag pinned in src/unidec/UPSTREAM) on example spectra that
## ship with UniDec and writes small reference files to
## tests/testthat/ref/. The R test tests/testthat/test-parity.R compares
## unidecr against these files.
##
## Usage (from the repository root):
##     python3 -m venv .venv-parity
##     .venv-parity/bin/pip install "unidec==<version from UPSTREAM>"
##     .venv-parity/bin/python tools/parity/make_references.py
##
## See tools/parity/README.md for details and platform notes.

import argparse
import datetime
import gzip
import hashlib
import os
import platform
import re
import shutil
import sys
import tempfile

import numpy as np

## Example spectra bundled with UniDec in "unidec/bin/Example Data".
## Each one is run with the configuration file UniDec ships next to it,
## so the parameters are UniDec's own, not ours.
SPECTRA = {
    "groel": "GroEL UniDec.txt",
    "bsa": "BSA.txt",
    "popc_nanodisc": "POPC_Nanodiscs.txt",
}

## Per-peak fields written to peaks.tsv.
PEAK_FIELDS = ["mass", "height", "errorFWHM", "dscore", "mscore", "uscore",
               "fscore", "cs_score"]

## float32 needs 9 significant digits to round-trip exactly.
FMT = "%.9g"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_upstream(path):
    """Return the pinned tag and the per-file checksums from UPSTREAM."""
    tag, sums = None, {}
    with open(path) as f:
        for line in f:
            m = re.match(r"^Tag:\s*(\S+)", line)
            if m:
                tag = m.group(1)
            m = re.match(r"^\s+([0-9a-f]{64})\s+(\S+)\s*$", line)
            if m:
                sums[m.group(2)] = m.group(1)
    if tag is None:
        sys.exit("No 'Tag:' line in " + path)
    return tag, sums


def check_versions(unidec_mod, tag, sums):
    """Stop unless Python UniDec is the release of the pinned tag."""
    from unidec._version import __version__ as pyver
    want = tag.lstrip("v.")
    if pyver != want:
        sys.exit("Python UniDec is %s but src/unidec/UPSTREAM pins %s.\n"
                 "Install it with: pip install \"unidec==%s\""
                 % (pyver, tag, want))
    ## The wheel ships the C sources its binary was built from. They must
    ## be the files we vendored, or the comparison means nothing.
    srcdir = os.path.join(os.path.dirname(unidec_mod.__file__), "src")
    bad = []
    for name, digest in sums.items():
        p = os.path.join(srcdir, name)
        if name == "LICENSE":
            continue
        if not os.path.exists(p) or sha256(p) != digest:
            bad.append(name)
    if bad:
        sys.exit("C sources in the installed UniDec differ from "
                 "src/unidec/UPSTREAM: " + ", ".join(bad))
    return pyver


def write_matrix(path, x, header):
    x = np.atleast_2d(np.asarray(x, dtype=np.float64))
    ## Fixed gzip mtime keeps reruns byte-identical.
    with open(path, "wb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", compresslevel=9,
                           mtime=0, filename="") as gz:
            gz.write(("\t".join(header) + "\n").encode())
            np.savetxt(gz, x, fmt=FMT, delimiter="\t")


def run_one(engine, example_dir, filename, outdir):
    work = tempfile.mkdtemp(prefix="unidecr-parity-")
    try:
        stem = os.path.splitext(filename)[0]
        shutil.copy(os.path.join(example_dir, filename), work)
        confsrc = os.path.join(example_dir, stem + "_unidecfiles")
        shutil.copytree(confsrc, os.path.join(work, stem + "_unidecfiles"))

        eng = engine.UniDec()
        eng.open_file(filename, work, silent=True)
        eng.process_data(silent=True)
        if eng.run_unidec(silent=True) != 0:
            sys.exit("UniDec run failed for " + filename)
        ## Core output before pick_peaks() rescales it in place.
        massdat = np.array(eng.data.massdat, copy=True)
        fitdat = np.array(eng.data.fitdat, copy=True)
        eng.pick_peaks()

        os.makedirs(outdir, exist_ok=True)
        ## The exact configuration UniDec used, as written for the core.
        shutil.copy(eng.config.confname, os.path.join(outdir, "config.dat"))
        write_matrix(os.path.join(outdir, "input_raw.txt.gz"),
                     eng.data.rawdata[:, :2], ["mz", "intensity"])
        write_matrix(os.path.join(outdir, "input_processed.txt.gz"),
                     eng.data.data2, ["mz", "intensity"])
        write_matrix(os.path.join(outdir, "mass.txt.gz"),
                     massdat, ["mass", "intensity"])
        write_matrix(os.path.join(outdir, "fit.txt.gz"),
                     np.column_stack([eng.data.data2[:, 0], fitdat]),
                     ["mz", "fit"])
        with open(os.path.join(outdir, "peaks.tsv"), "w") as f:
            f.write("\t".join(PEAK_FIELDS) + "\n")
            for p in eng.pks.peaks:
                f.write("\t".join(FMT % float(getattr(p, k))
                                  for k in PEAK_FIELDS) + "\n")
        with open(os.path.join(outdir, "summary.dcf"), "w") as f:
            f.write("Spectrum: %s\n" % filename)
            f.write("InputSHA256: %s\n"
                    % sha256(os.path.join(example_dir, filename)))
            f.write("RSquared: %s\n" % (FMT % eng.config.error))
            f.write("UniScore: %s\n" % (FMT % eng.pks.uniscore))
            f.write("NumPeaks: %d\n" % len(eng.pks.peaks))
    finally:
        shutil.rmtree(work, ignore_errors=True)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.normpath(os.path.join(here, "..", ".."))
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=os.path.join(root, "tests", "testthat",
                                                  "ref"))
    ap.add_argument("--only", nargs="*", choices=sorted(SPECTRA))
    args = ap.parse_args()

    import unidec
    from unidec import engine
    tag, sums = read_upstream(os.path.join(root, "src", "unidec",
                                           "UPSTREAM"))
    pyver = check_versions(unidec, tag, sums)
    bindir = os.path.join(os.path.dirname(unidec.__file__), "bin")
    example_dir = os.path.join(bindir, "Example Data")
    exe = engine.UniDec().config.UniDecPath

    for key in (args.only or sorted(SPECTRA)):
        print("Running", key, flush=True)
        run_one(engine, example_dir, SPECTRA[key],
                os.path.join(args.out, key))

    with open(os.path.join(args.out, "PROVENANCE"), "w") as f:
        f.write("Note: Written by tools/parity/make_references.py; "
                "do not edit by hand.\n")
        f.write("UniDecTag: %s\n" % tag)
        f.write("PythonUniDec: %s\n" % pyver)
        f.write("Engine: %s\n" % os.path.basename(exe))
        f.write("EngineSHA256: %s\n" % sha256(exe))
        f.write("Platform: %s %s\n" % (platform.system(),
                                       platform.machine()))
        f.write("Python: %s\n" % platform.python_version())
        f.write("NumPy: %s\n" % np.__version__)
        f.write("Created: %s\n" % datetime.date.today().isoformat())
        f.write("Spectra: %s\n" % ", ".join(sorted(args.only or SPECTRA)))
        f.write("Source: UniDec 'Example Data' (Modified BSD, see "
                "src/unidec/LICENSE)\n")


if __name__ == "__main__":
    main()
