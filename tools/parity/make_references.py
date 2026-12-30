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
import ctypes
import ctypes.util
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

## Change to UniDec's C sources for the program given with --engine.
PATCH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     "point-smoothing-double.patch")

## Example spectra bundled with UniDec in "unidec/bin/Example Data".
## Each one is run with the configuration file UniDec ships next to it,
## so the parameters are UniDec's own, not ours.
SPECTRA = {
    "groel": "GroEL UniDec.txt",
    "bsa": "BSA.txt",
    "popc_nanodisc": "POPC_Nanodiscs.txt",
    "adh": "ADH.txt",
    "groel_hcd": "GroEL HCD UniDec.txt",
}

## Preprocessing variants: one example spectrum run through Python
## UniDec's preprocessing only, with the settings below on top of the
## configuration UniDec ships for it. They switch on the steps that the
## shipped configurations leave off, one at a time, and once together.
## Written by --prep to <out>/prep/<name>/.
PREP_VARIANTS = {
    "smooth": ("groel", {"smooth": 2}),
    "detectoreff": ("groel", {"detectoreffva": 20}),
    "smash": ("groel", {"smashflag": 1, "smashlist": [[11500.0, 20.0]]}),
    "linflag0": ("groel", {"mzbins": 1, "linflag": 0}),
    "linflag1": ("groel", {"mzbins": 1, "linflag": 1}),
    "linflag2": ("groel", {"mzbins": 3, "linflag": 2}),
    "linflag3": ("groel", {"mzbins": 1, "linflag": 3}),
    "linflag4": ("groel", {"mzbins": 1, "linflag": 4}),
    "subtype0": ("groel", {"subtype": 0, "subbuff": 1}),
    "subtype1": ("groel", {"subtype": 1, "subbuff": 50}),
    "subtype3": ("groel", {"subtype": 3, "subbuff": 0.05}),
    ## The raw GroEL data have m/z gaps wider than the windows of
    ## subtypes 4 and 5, which UniDec cannot handle (empty window), so
    ## these two run on the even axis of linflag 3.
    "subtype4": ("groel", {"subtype": 4, "subbuff": 4, "mzbins": 1,
                           "linflag": 3}),
    "subtype5": ("groel", {"subtype": 5, "subbuff": 20, "mzbins": 1,
                           "linflag": 3}),
    "reduction": ("groel", {"reductionpercent": 30}),
    "threshold": ("groel", {"intthresh": 0.02}),
    ## A negative reductionpercent keeps only local maxima (peakdetect).
    "peakreduction": ("groel", {"reductionpercent": -10,
                                "intthresh": 0.01}),
    "combined": ("groel", {"smooth": 1, "detectoreffva": 20, "mzbins": 1,
                           "linflag": 3, "subtype": 4, "subbuff": 3,
                           "reductionpercent": 20, "intthresh": 0.01}),
}

## Matching of peak masses to species (UniDec's Mass and Oligomer Tools).
## Each case takes the masses of a reference peak list (or its own list)
## and an oligomer table as UniDec holds it: base offset, mass, minimum
## and maximum count, name. The masses of the building blocks are round
## values near the real ones; the test compares arithmetic, not biology.
## Written by --match to <out>/match/<name>/.
MATCH_CASES = {
    "adh_subunits": ("adh", False, 600.0, [
        [0, 36850.0, 0, 5, "ADH"]]),
    "hcd_mixed": ("groel_hcd", False, 1000.0, [
        [0, 57200.0, 0, 14, "GroEL"], [0, 60.0, 0, 5, "adduct"]]),
    "popc_mixed": ("popc_nanodisc", False, 30.0, [
        [0, 22044.0, 2, 2, "MSP"], [0, 760.08, 60, 200, "POPC"],
        [0, 21.98, 0, 10, "Na"]]),
    "popc_isolated": ("popc_nanodisc", True, 200.0, [
        [0, 760.08, 0, 250, "POPC"], [0, 44088.0, 0, 4, "MSP dimer"]]),
    ## Ties (two B weigh as much as one A) and masses off every species.
    "ties": ([1000.0, 1250.0, 1500.0, 2000.0, 700.0, 5000.0], False,
             300.0, [[0, 1000.0, 0, 2, "A"], [0, 500.0, 0, 3, "B"],
                     [0, 250.0, 0, 1, "C"]]),
    ## Differences between consecutive peaks as masses: matchShifts().
    "popc_shifts": ("diff:popc_nanodisc", False, 15.0, [
        [0, 760.08, 0, 5, "POPC"], [0, 21.98, 0, 2, "Na"]]),
}

## Comparison of samples (UniDec's MetaUniDec). The samples share the
## mass bin of 10 Da but not the ends of their mass axes.
## - "masses": MetaUniDec reads the stored mass distributions
##   (mass.txt.gz), so only the comparison itself is tested, with all
##   ways to read, normalise and pick below;
## - "pipeline": MetaUniDec first deconvolves the stored core inputs
##   (engine_input.txt.gz) with one configuration for all samples. Only
##   peaks well above the noise, read as heights, because rounding
##   differences of the core move the weak ones.
## Written by --quantify to <out>/quantify/<name>/.
QUANT_CONFIG = {"numit": 50, "startz": 1, "endz": 50, "masslb": 5000.0,
                "massub": 500000.0, "massbins": 10.0, "mzsig": 5.0,
                "psfun": 0, "zzsig": 1.0, "psig": 1.0, "beta": 0.0,
                "peakwindow": 500.0, "peakthresh": 0.02}

## How the peaks are read: exchoice (0 height, 1 local maximum) and
## exwindow (Da). 55 Da is not a multiple of the mass bin.
QUANT_READS = [(0, 10.0), (1, 10.0), (1, 55.0), (1, 500.0)]

## Peak settings, each with its own peak list.
QUANT_PEAKS = {
    "default": {},
    "peakSum": {"peaknorm": 2},
    "unscaled": {"datanorm": 0},
    "absolute": {"datanorm": 0, "normthresh": 0, "peakthresh": 0.1},
}

## Masses of the user's own (UniDec's ultraextract): on a peak, between
## two bins, and beyond the end of some or all mass axes.
QUANT_MASSES = [5803.0, 57200.0, 66433.0, 147500.0, 147514.9, 250000.0,
                400000.0, 499000.0, 499990.0]

QUANT_CASES = {
    "masses": {"samples": ["adh", "bsa", "groel_hcd", "popc_nanodisc"],
               "config": {}, "reads": QUANT_READS, "peaks": QUANT_PEAKS,
               "own": QUANT_MASSES},
    "pipeline": {"samples": ["adh", "bsa", "groel_hcd"],
                 "config": {"peakthresh": 0.1}, "reads": [(0, 10.0)],
                 "peaks": {"default": {}}, "own": []},
}

## UniDec's presets, by the name unidecr gives them, and the keywords
## that at least one of them sets.
PRESETS = {
    "lowResNative": "default_low_res",
    "highResNative": "default_high_res",
    "nanodisc": "default_nanodisc",
}
PRESET_KEYWORDS = ["mzbins", "linflag", "adductmass", "startz", "endz",
                   "masslb", "massub", "massbins", "mzsig", "psfun",
                   "molig", "msig", "numit", "zzsig", "psig", "poolflag"]

## Per-peak fields written to peaks.tsv.
PEAK_FIELDS = ["mass", "height", "errorFWHM", "dscore", "mscore", "uscore",
               "fscore", "cs_score"]

## Peak values of UniDec's peak export (export_params()), written by
## --params to <out>/<spectrum>/peakparams.tsv: columns of
## eng.peakparams by position, then three areas. "area" uses the
## automatic integration range (the peak window on either side) and
## peaknorm 1, "areaRange" the range PARAM_RANGE (in mass bins, relative
## to the peak) and "areaSum" the automatic range and peaknorm 2.
PARAM_FIELDS = {"mass": 0, "avgCharge": 2, "sdCharge": 3, "centroid": 6,
                "sdMass": 8}
PARAM_RANGE = (-20, 10)

## Spectra whose charge state grids are stored too (massgrid.txt.gz and
## mzgrid.txt.gz: masses or m/z in rows, charge states in columns), so
## that the values computed from them can be compared exactly. Only the
## smallest; the other grids take megabytes.
PARAM_GRIDS = ["groel"]

## float32 needs 9 significant digits to round-trip exactly; float64
## needs 17. Spectra that Python holds in double precision (raw and
## preprocessed input) are written with 17, so that no value is rounded,
## for example a crop bound equal to the last raw m/z.
FMT = "%.9g"
FMT_DOUBLE = "%.17g"

## Conditioning probe: the core is run again on its input with every
## nonzero intensity moved by one float32 step (direction from a fixed
## seed, so reruns stay byte-identical). The resulting change of the mass
## distribution and fit, relative to their maxima, says how strongly this
## spectrum amplifies rounding differences such as another compiler's.
## The R tests derive their tolerances from it.
PROBE_SEEDS = [1, 2, 3]

## The C library's strtof(), which the UniDec core uses to read its input
## file (readfile() in udio.c). Calling it here gives the exact float32
## values the core works on, without a detour through double precision.
_libc = ctypes.CDLL(ctypes.util.find_library("c"))
_libc.strtof.restype = ctypes.c_float
_libc.strtof.argtypes = [ctypes.c_char_p, ctypes.POINTER(ctypes.c_char_p)]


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


def read_engine_input(path):
    """Return the core's input file as the float32 values the core reads.

    Python UniDec writes the processed spectrum for the core with
    fmt='%f' (six decimals), so the core never sees the full-precision
    spectrum. These are the values it does see. The check against
    float32(double(text)) guarantees that R, which reads the stored
    values as double and converts them to float, gets the same bits."""
    vals = []
    with open(path, "rb") as f:
        for tok in f.read().split():
            v = np.float32(_libc.strtof(tok, None))
            if v != np.float32(float(tok)):
                sys.exit("Double rounding in %s: %s" % (path, tok.decode()))
            vals.append(v)
    x = np.array(vals, dtype=np.float32).reshape(-1, 2)
    return x


def max_rel_diff(obs, ref):
    return float(np.max(np.abs(obs - ref)) / np.max(np.abs(ref)))


def write_engine_input(path, x):
    ## %.9g reproduces float32 values exactly through strtof().
    np.savetxt(path, x.astype(np.float64), fmt=FMT, delimiter=" ")


def probe_conditioning(eng, engine_input, massdat, fitdat):
    """Largest relative change of mass and fit after a one-ulp nudge."""
    dmass, dfit = 0.0, 0.0
    for seed in PROBE_SEEDS:
        rng = np.random.default_rng(seed)
        x = engine_input.copy()
        y = x[:, 1]
        up = rng.random(y.shape) < 0.5
        target = np.where(up, np.float32(np.inf), np.float32(-np.inf))
        nz = y != 0
        y[nz] = np.nextafter(y[nz], target[nz]).astype(np.float32)
        write_engine_input(eng.config.infname, x)
        if eng.run_unidec(silent=True) != 0:
            sys.exit("Conditioning run failed")
        m = np.asarray(eng.data.massdat)
        if m.shape != massdat.shape:
            sys.exit("Conditioning run changed the mass axis length")
        dmass = max(dmass, max_rel_diff(m[:, 1], massdat[:, 1]))
        dfit = max(dfit, max_rel_diff(np.asarray(eng.data.fitdat), fitdat))
    return dmass, dfit


def probe_decimals(eng, massdat):
    """Relative change of the mass distribution without the rounding of
    the core's input to six decimals."""
    write_engine_input(eng.config.infname,
                       np.asarray(eng.data.data2, dtype=np.float32))
    if eng.run_unidec(silent=True) != 0:
        sys.exit("Run without rounding failed")
    m = np.asarray(eng.data.massdat)
    ## The axis can be a few points longer or shorter at its ends.
    _, i, j = np.intersect1d(np.round(m[:, 0], 3), np.round(massdat[:, 0], 3),
                             return_indices=True)
    if len(i) < 0.99 * len(massdat):
        sys.exit("Run without rounding changed the mass axis")
    return max_rel_diff(m[i, 1], massdat[j, 1])


def write_matrix(path, x, header, fmt=FMT):
    x = np.atleast_2d(np.asarray(x, dtype=np.float64))
    ## Fixed gzip mtime keeps reruns byte-identical.
    with open(path, "wb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", compresslevel=9,
                           mtime=0, filename="") as gz:
            gz.write(("\t".join(header) + "\n").encode())
            np.savetxt(gz, x, fmt=fmt, delimiter="\t")


def run_one(engine, example_dir, filename, outdir, exe):
    work = tempfile.mkdtemp(prefix="unidecr-parity-")
    try:
        stem = os.path.splitext(filename)[0]
        shutil.copy(os.path.join(example_dir, filename), work)
        confsrc = os.path.join(example_dir, stem + "_unidecfiles")
        shutil.copytree(confsrc, os.path.join(work, stem + "_unidecfiles"))

        eng = engine.UniDec()
        eng.open_file(filename, work, silent=True)
        eng.config.UniDecPath = exe
        eng.process_data(silent=True)
        ## The exact input of the core, read before run_unidec() can
        ## touch it.
        engine_input = read_engine_input(eng.config.infname)
        if engine_input.shape != eng.data.data2.shape:
            sys.exit("Core input and processed data differ in size for "
                     + filename)
        if eng.run_unidec(silent=True) != 0:
            sys.exit("UniDec run failed for " + filename)
        ## Core output before pick_peaks() rescales it in place.
        massdat = np.array(eng.data.massdat, copy=True)
        fitdat = np.array(eng.data.fitdat, copy=True)
        eng.pick_peaks()
        peaks = [[float(getattr(p, k)) for k in PEAK_FIELDS]
                 for p in eng.pks.peaks]
        uniscore = eng.pks.uniscore
        rsquared = eng.config.error
        ## Last, because it reruns the core and overwrites eng.data.
        dmass, dfit = probe_conditioning(eng, engine_input, massdat, fitdat)
        ddecimals = probe_decimals(eng, massdat)

        os.makedirs(outdir, exist_ok=True)
        ## The exact configuration UniDec used, as written for the core.
        shutil.copy(eng.config.confname, os.path.join(outdir, "config.dat"))
        write_matrix(os.path.join(outdir, "input_raw.txt.gz"),
                     eng.data.rawdata[:, :2], ["mz", "intensity"], FMT_DOUBLE)
        write_matrix(os.path.join(outdir, "input_processed.txt.gz"),
                     eng.data.data2, ["mz", "intensity"], FMT_DOUBLE)
        write_matrix(os.path.join(outdir, "engine_input.txt.gz"),
                     engine_input, ["mz", "intensity"])
        write_matrix(os.path.join(outdir, "mass.txt.gz"),
                     massdat, ["mass", "intensity"])
        write_matrix(os.path.join(outdir, "fit.txt.gz"),
                     np.column_stack([eng.data.data2[:, 0], fitdat]),
                     ["mz", "fit"])
        with open(os.path.join(outdir, "peaks.tsv"), "w") as f:
            f.write("\t".join(PEAK_FIELDS) + "\n")
            for p in peaks:
                f.write("\t".join(FMT % v for v in p) + "\n")
        with open(os.path.join(outdir, "summary.dcf"), "w") as f:
            f.write("Spectrum: %s\n" % filename)
            f.write("InputSHA256: %s\n"
                    % sha256(os.path.join(example_dir, filename)))
            f.write("RSquared: %s\n" % (FMT % rsquared))
            f.write("UniScore: %s\n" % (FMT % uniscore))
            f.write("NumPeaks: %d\n" % len(peaks))
            f.write("MassSensitivity: %s\n" % ("%.3g" % dmass))
            f.write("FitSensitivity: %s\n" % ("%.3g" % dfit))
            f.write("DecimalsSensitivity: %s\n" % ("%.3g" % ddecimals))
    finally:
        shutil.rmtree(work, ignore_errors=True)


def run_prep_variant(engine, example_dir, base, settings, outdir):
    """Preprocess one spectrum with extra settings; write the result."""
    work = tempfile.mkdtemp(prefix="unidecr-parity-")
    try:
        filename = SPECTRA[base]
        stem = os.path.splitext(filename)[0]
        shutil.copy(os.path.join(example_dir, filename), work)
        confsrc = os.path.join(example_dir, stem + "_unidecfiles")
        shutil.copytree(confsrc, os.path.join(work, stem + "_unidecfiles"))
        eng = engine.UniDec()
        eng.open_file(filename, work, silent=True)
        for key, value in settings.items():
            if key == "smashlist":
                value = np.array(value, dtype=float)
            setattr(eng.config, key, value)
        eng.process_data(silent=True)
        os.makedirs(outdir, exist_ok=True)
        shutil.copy(eng.config.confname, os.path.join(outdir, "config.dat"))
        write_matrix(os.path.join(outdir, "input_processed.txt.gz"),
                     eng.data.data2, ["mz", "intensity"], FMT_DOUBLE)
        with open(os.path.join(outdir, "variant.dcf"), "w") as f:
            f.write("Base: %s\n" % base)
            for key in sorted(settings):
                v = np.ravel(np.asarray(settings[key], dtype=float))
                f.write("%s: %s\n" % (key, " ".join("%.17g" % a
                                                     for a in v)))
    finally:
        shutil.rmtree(work, ignore_errors=True)


def engine_path(args, engine):
    """The program that runs the C core."""
    if args.engine:
        return os.path.abspath(args.engine)
    return engine.UniDec().config.UniDecPath


def engine_provenance(args, exe, pyver):
    """The PROVENANCE lines on the program that ran the C core."""
    lines = "Engine: %s\n" % os.path.basename(exe)
    if args.engine:
        lines += ("EngineSource: C sources of UniDec %s with "
                  "tools/parity/%s\n" % (pyver, os.path.basename(PATCH)))
        return lines + "PatchSHA256: %s\n" % sha256(PATCH)
    return lines + "EngineSHA256: %s\n" % sha256(exe)


def check_provenance(out, pyver):
    """Stop unless the references were made with this Python UniDec."""
    prov = {}
    with open(os.path.join(out, "PROVENANCE")) as f:
        for line in f:
            if ":" in line:
                k, v = line.split(":", 1)
                prov[k.strip()] = v.strip()
    if prov.get("PythonUniDec") != pyver:
        sys.exit("Python UniDec is %s but the references were made with "
                 "%s." % (pyver, prov.get("PythonUniDec")))


def prep_main(args, root):
    """--prep: write the preprocessing variants to <out>/prep/.

    Only Python code runs, so the check is on the Python UniDec release
    of the existing references (PROVENANCE), not on the C sources."""
    import unidec
    from unidec import engine
    from unidec._version import __version__ as pyver
    check_provenance(args.out, pyver)
    example_dir = os.path.join(os.path.dirname(unidec.__file__), "bin",
                               "Example Data")
    for name in sorted(PREP_VARIANTS):
        base, settings = PREP_VARIANTS[name]
        print("Preprocessing variant", name, flush=True)
        outdir = os.path.join(args.out, "prep", name)
        run_prep_variant(engine, example_dir, base, settings, outdir)
    with open(os.path.join(args.out, "prep", "PROVENANCE"), "w") as f:
        f.write("Note: Written by tools/parity/make_references.py --prep; "
                "do not edit by hand.\n")
        f.write("PythonUniDec: %s\n" % pyver)
        f.write("Platform: %s %s\n" % (platform.system(),
                                       platform.machine()))
        f.write("Python: %s\n" % platform.python_version())
        f.write("NumPy: %s\n" % np.__version__)
        import scipy
        f.write("SciPy: %s\n" % scipy.__version__)
        f.write("Created: %s\n" % datetime.date.today().isoformat())
        f.write("Variants: %s\n" % ", ".join(sorted(PREP_VARIANTS)))


def run_match_case(out, source, isolated, tolerance, table, outdir):
    """Match one list of masses with UniDec; write input and result."""
    from unidec import tools as ud
    from unidec.modules import peakstructure, unidecstructure
    if isinstance(source, str):
        base = source.split(":")[-1]
        with open(os.path.join(out, base, "peaks.tsv")) as f:
            masses = [float(line.split("\t")[0])
                      for line in f.readlines()[1:]]
    else:
        base, masses = "none", source

    def as_peaks(x):
        pks = peakstructure.Peaks()
        pks.add_peaks(np.column_stack((x, np.ones(len(x)))))
        return pks

    if isinstance(source, str) and source.startswith("diff:"):
        masses = list(as_peaks(masses).diffs_consecutive()[1:])
    pks = as_peaks(masses)
    oligos = np.array(table)
    box = unidecstructure.OligomerContainer()
    box.make_oligomers(isolated=isolated, oligomerlist=oligos)
    masslist = np.array(box.oligomasslist)
    names = np.array(box.oligonames)
    _, numbers = ud.match(pks, masslist, names, oligos,
                          tolerance=tolerance, return_numbers=True)
    box.oligomasslist, box.oligonames = masslist, names
    _, _, nmatches = box.get_alts(pks, tolerance=tolerance)

    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "case.dcf"), "w") as f:
        f.write("Base: %s\n" % base)
        f.write("Isolated: %s\n" % str(isolated).upper())
        f.write("Tolerance: %s\n" % (FMT_DOUBLE % tolerance))
        f.write("Combinations: %d\n" % len(masslist))
    with open(os.path.join(outdir, "species.tsv"), "w") as f:
        f.write("name\tmass\tmin\tmax\n")
        for row in table:
            f.write("%s\t%s\t%d\t%d\n" % (row[4], FMT_DOUBLE % row[1],
                                          row[2], row[3]))
    with open(os.path.join(outdir, "matches.tsv"), "w") as f:
        f.write("\t".join(["mass", "matchMass", "matchError", "nMatches",
                           "label"] + ["n%d" % (i + 1)
                                       for i in range(len(table))]) + "\n")
        for p, n, alts in zip(pks.peaks, numbers, nmatches):
            f.write("\t".join([FMT_DOUBLE % p.mass, FMT_DOUBLE % p.match,
                               FMT_DOUBLE % p.matcherror, "%d" % alts,
                               p.label.strip()]
                              + ["%d" % v for v in n]) + "\n")


def match_main(args):
    """--match: write the matching cases to <out>/match/."""
    from unidec._version import __version__ as pyver
    check_provenance(args.out, pyver)
    for name in sorted(MATCH_CASES):
        source, isolated, tolerance, table = MATCH_CASES[name]
        print("Matching case", name, flush=True)
        run_match_case(args.out, source, isolated, tolerance, table,
                       os.path.join(args.out, "match", name))
    with open(os.path.join(args.out, "match", "PROVENANCE"), "w") as f:
        f.write("Note: Written by tools/parity/make_references.py "
                "--match; do not edit by hand.\n")
        f.write("PythonUniDec: %s\n" % pyver)
        f.write("Platform: %s %s\n" % (platform.system(),
                                       platform.machine()))
        f.write("Python: %s\n" % platform.python_version())
        f.write("NumPy: %s\n" % np.__version__)
        f.write("Created: %s\n" % datetime.date.today().isoformat())
        f.write("Cases: %s\n" % ", ".join(sorted(MATCH_CASES)))


def settings_main(args):
    """--settings: write peak_width.tsv and presets.tsv to <out>.

    peak_width.tsv: UniDec's automatic peak width on the stored
    preprocessed spectra, and the width and squared error of each of the
    three peak shapes in the window UniDec chose. presets.tsv: the
    keywords that UniDec's presets set. Only Python code runs."""
    from unidec import tools
    from unidec._version import __version__ as pyver
    from unidec.modules.unidecstructure import UniDecConfig
    check_provenance(args.out, pyver)
    fits = []
    isolated_peak_fit = tools.isolated_peak_fit

    def record(x, y, psfun, **kwargs):
        fit, fitdat = isolated_peak_fit(x, y, psfun, **kwargs)
        fits.append((len(x), fit[0, 0], np.sum((y - fitdat) ** 2)))
        return fit, fitdat

    tools.isolated_peak_fit = record
    with open(os.path.join(args.out, "peak_width.tsv"), "w") as f:
        f.write("spectrum\twidth\tpsfun\tmz\tpoints\t" + "\t".join(
            "width%d\tsse%d" % (k, k) for k in range(3)) + "\n")
        for key in sorted(SPECTRA):
            data = np.loadtxt(os.path.join(args.out, key,
                                           "input_processed.txt.gz"),
                              skiprows=1)
            fits.clear()
            fwhm, psfun, mz = tools.auto_peak_width(data)
            row = [fwhm, psfun, mz, fits[0][0]]
            for _, width, sse in fits:
                row += [width, sse]
            f.write(key + "\t" + "\t".join(FMT % v for v in row) + "\n")
    with open(os.path.join(args.out, "presets.tsv"), "w") as f:
        f.write("preset\tkeyword\tvalue\n")
        for name, method in PRESETS.items():
            config = UniDecConfig()
            config.default_decon_params()
            getattr(config, method)()
            for key in PRESET_KEYWORDS:
                f.write("%s\t%s\t%s\n"
                        % (name, key, FMT_DOUBLE % getattr(config, key)))


def run_params(engine, example_dir, filename, outdir, exe, grids=False):
    """Write the peak export values of one spectrum (peakparams.tsv)."""
    work = tempfile.mkdtemp(prefix="unidecr-parity-")
    try:
        stem = os.path.splitext(filename)[0]
        shutil.copy(os.path.join(example_dir, filename), work)
        confsrc = os.path.join(example_dir, stem + "_unidecfiles")
        shutil.copytree(confsrc, os.path.join(work, stem + "_unidecfiles"))
        eng = engine.UniDec()
        eng.open_file(filename, work, silent=True)
        eng.config.UniDecPath = exe
        eng.process_data(silent=True)
        if eng.run_unidec(silent=True) != 0:
            sys.exit("UniDec run failed for " + filename)
        ## The run must reproduce the committed mass distribution.
        ref = np.loadtxt(os.path.join(outdir, "mass.txt.gz"), skiprows=1)
        if (ref.shape != eng.data.massdat.shape or
                max_rel_diff(eng.data.massdat[:, 1], ref[:, 1]) > 1e-8):
            sys.exit("Mass distribution differs from the reference for "
                     + filename)
        eng.pick_peaks()
        areas = {}
        bins = eng.config.massbins
        for name, lb, ub, norm in (
                ("area", "", "", 1),
                ("areaRange", PARAM_RANGE[0] * bins,
                 PARAM_RANGE[1] * bins, 1),
                ("areaSum", "", "", 2)):
            eng.config.integratelb, eng.config.integrateub = lb, ub
            eng.config.peaknorm = norm
            eng.export_params(silent=True)
            areas[name] = eng.peakparams[:, 5]
        values = [eng.peakparams[:, i] for i in PARAM_FIELDS.values()]
        with open(os.path.join(outdir, "peakparams.tsv"), "w") as f:
            f.write("\t".join(list(PARAM_FIELDS) + list(areas)) + "\n")
            for row in np.column_stack(values + list(areas.values())):
                f.write("\t".join(FMT % v for v in row) + "\n")
        if grids:
            nz = len(eng.data.ztab)
            header = ["z%d" % z for z in eng.data.ztab]
            write_matrix(os.path.join(outdir, "massgrid.txt.gz"),
                         np.reshape(eng.data.massgrid, (-1, nz)), header)
            write_matrix(os.path.join(outdir, "mzgrid.txt.gz"),
                         np.reshape(eng.data.mzgrid[:, 2], (-1, nz)),
                         header)
    finally:
        shutil.rmtree(work, ignore_errors=True)


def params_main(args):
    """--params: add peakparams.tsv to the existing references."""
    import unidec
    from unidec import engine
    from unidec._version import __version__ as pyver
    check_provenance(args.out, pyver)
    example_dir = os.path.join(os.path.dirname(unidec.__file__), "bin",
                               "Example Data")
    exe = engine_path(args, engine)
    for key in (args.only or sorted(SPECTRA)):
        print("Peak values", key, flush=True)
        run_params(engine, example_dir, SPECTRA[key],
                   os.path.join(args.out, key), exe, key in PARAM_GRIDS)


def quant_engine(out, name, settings, work, exe):
    """A MetaUniDec project with the samples of one case."""
    from unidec.metaunidec import mudeng

    def read(sample, filename):
        return np.loadtxt(os.path.join(out, sample, filename), skiprows=1,
                          dtype=np.float32)

    case = QUANT_CASES[name]
    eng = mudeng.MetaUniDec()
    path = os.path.join(work, name + ".hdf5")
    eng.data.new_file(path)
    eng.setup_filenames(path)
    eng.config.UniDecPath = exe
    for key, value in {**QUANT_CONFIG, **case["config"],
                       **settings}.items():
        setattr(eng.config, key, value)
    for sample in case["samples"]:
        eng.data.add_data(read(sample, "engine_input.txt.gz"), name=sample,
                          export=False)
    if name == "masses":
        for s in eng.data.spectra:
            s.massdat = read(s.name, "mass.txt.gz")
            ## ultraextract also reads the grids; one charge state will do.
            s.massgrid = s.massdat[:, 1]
            s.zdata = np.array([[1.0, 1.0]])
    eng.data.export_hdf5()
    eng.config.write_hdf5()
    if name == "pipeline":
        ## Deconvolution only: the samples are preprocessed already.
        if mudeng.metaunidec_call(eng.config, "-decon") != 0:
            sys.exit("MetaUniDec run failed")
    eng.data.import_hdf5()
    return eng


def quant_own_masses(eng, masses):
    """Read `masses` in every sample with UniDec's ultraextract."""
    import h5py
    from unidec.metaunidec import mudeng
    from unidec.modules.hdf5_tools import replace_dataset
    with h5py.File(eng.config.hdf_file, "a") as hdf:
        replace_dataset(hdf.require_group("peaks"), "ultrapeakdata",
                        np.array(masses, dtype=np.float32))
    if mudeng.metaunidec_call(eng.config, "-ultraextract") != 0:
        sys.exit("ultraextract failed")
    with h5py.File(eng.config.hdf_file, "r") as hdf:
        return np.array(hdf["peaks"]["ultraextracts"]).T


def run_quant_case(out, name, outdir, exe):
    """Compare the samples of one case with MetaUniDec."""
    from unidec import tools
    case = QUANT_CASES[name]
    work = tempfile.mkdtemp(prefix="unidecr-parity-")
    try:
        os.makedirs(outdir, exist_ok=True)
        eng = quant_engine(out, name, {}, work, exe)
        conf = os.path.join(outdir, "config.dat")
        eng.config.config_export(conf)
        ## Without the temporary folder, so that reruns are identical.
        with open(conf) as f:
            text = f.read().replace(work + os.sep, "")
        with open(conf, "w") as f:
            f.write(text)
        rows = []
        for eng.config.exchoice, eng.config.exwindow in case["reads"]:
            for eng.config.exnorm in range(5):
                eng.pick_peaks()
                blocks = [(0, [p.mass for p in eng.pks.peaks],
                           eng.data.exgrid)]
                if case["own"]:
                    blocks.append((1, case["own"],
                                   quant_own_masses(eng, case["own"])))
                for own, masses, values in blocks:
                    rows += [[own, eng.config.exchoice, eng.config.exwindow,
                              eng.config.exnorm, m] + list(v)
                             for m, v in zip(masses, values)]
        write_matrix(os.path.join(outdir, "heights.txt.gz"), rows,
                     ["own", "exchoice", "window", "exnorm", "mass"]
                     + case["samples"])

        ## Areas of the picked peaks in every sample, each sample scaled
        ## to a maximum of 1 (import_hdf5()), with the function of
        ## UniDec's peak export.
        w = eng.config.peakwindow
        rows = [[p.mass] + [tools.integrate(s.massdat, p.mass - w,
                                            p.mass + w)[0]
                            for s in eng.data.spectra]
                for p in eng.pks.peaks]
        write_matrix(os.path.join(outdir, "areas.txt.gz"), rows,
                     ["mass"] + case["samples"])

        with open(os.path.join(outdir, "peaks.tsv"), "w") as f:
            f.write("settings\tmass\theight\tfwhm\tsdMassSamples\n")
            for label, settings in case["peaks"].items():
                ## A new project, as MetaUniDec sums the samples once.
                eng = quant_engine(out, name, settings, work, exe)
                eng.pick_peaks()
                for p in eng.pks.peaks:
                    f.write(label + "\t" + "\t".join(
                        FMT % v for v in (p.mass, p.height, p.errorFWHM,
                                          p.errorreplicate)) + "\n")
    finally:
        shutil.rmtree(work, ignore_errors=True)


def quant_main(args):
    """--quantify: write the comparison of samples to <out>/quantify/."""
    from unidec._version import __version__ as pyver
    check_provenance(args.out, pyver)
    from unidec import engine
    exe = engine_path(args, engine)
    for name in sorted(QUANT_CASES):
        print("Comparing samples:", name, flush=True)
        run_quant_case(args.out, name,
                       os.path.join(args.out, "quantify", name), exe)
    with open(os.path.join(args.out, "quantify", "PROVENANCE"), "w") as f:
        f.write("Note: Written by tools/parity/make_references.py "
                "--quantify; do not edit by hand.\n")
        f.write("PythonUniDec: %s\n" % pyver)
        f.write(engine_provenance(args, exe, pyver))
        f.write("Platform: %s %s\n" % (platform.system(),
                                       platform.machine()))
        f.write("Python: %s\n" % platform.python_version())
        f.write("NumPy: %s\n" % np.__version__)
        f.write("Created: %s\n" % datetime.date.today().isoformat())
        f.write("Cases: %s\n" % ", ".join(sorted(QUANT_CASES)))


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.normpath(os.path.join(here, "..", ".."))
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=os.path.join(root, "tests", "testthat",
                                                  "ref"))
    ap.add_argument("--only", nargs="*", choices=sorted(SPECTRA))
    ap.add_argument("--prep", action="store_true",
                    help="write only the preprocessing variants")
    ap.add_argument("--match", action="store_true",
                    help="write only the species matching cases")
    ap.add_argument("--settings", action="store_true",
                    help="write only peak_width.tsv and presets.tsv")
    ap.add_argument("--params", action="store_true",
                    help="write only the values of UniDec's peak export")
    ap.add_argument("--quantify", action="store_true",
                    help="write only the comparison of samples")
    ap.add_argument("--engine",
                    help="UniDec program built with " + os.path.basename(PATCH)
                         + ", used instead of the one in Python UniDec")
    args = ap.parse_args()
    ## UniDec's engine parses sys.argv itself (getopt in UniDec.__init__)
    ## and would treat our --out as its own output option.
    sys.argv = sys.argv[:1]
    if args.prep:
        prep_main(args, root)
        return
    if args.match:
        match_main(args)
        return
    if args.settings:
        settings_main(args)
        return
    if args.quantify:
        quant_main(args)
        return
    if args.params:
        params_main(args)
        return

    import unidec
    from unidec import engine
    if args.engine:
        from unidec._version import __version__ as pyver
        check_provenance(args.out, pyver)
        ## The tag of the release, as src/unidec/ may be pinned to a
        ## development commit.
        tag = "v." + pyver
    else:
        tag, sums = read_upstream(os.path.join(root, "src", "unidec",
                                               "UPSTREAM"))
        pyver = check_versions(unidec, tag, sums)
    bindir = os.path.join(os.path.dirname(unidec.__file__), "bin")
    example_dir = os.path.join(bindir, "Example Data")
    exe = engine_path(args, engine)

    for key in (args.only or sorted(SPECTRA)):
        print("Running", key, flush=True)
        run_one(engine, example_dir, SPECTRA[key],
                os.path.join(args.out, key), exe)
        run_params(engine, example_dir, SPECTRA[key],
                   os.path.join(args.out, key), exe, key in PARAM_GRIDS)

    with open(os.path.join(args.out, "PROVENANCE"), "w") as f:
        f.write("Note: Written by tools/parity/make_references.py; "
                "do not edit by hand.\n")
        f.write("UniDecTag: %s\n" % tag)
        f.write("PythonUniDec: %s\n" % pyver)
        f.write(engine_provenance(args, exe, pyver))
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
