# unidecr function map

What the package has now and what the MVP will have, grouped by role,
with a status per function. GitHub renders the Mermaid diagrams below.
This file is a developer resource and is excluded from the built package
(`^dev$` in `.Rbuildignore`).

Names in *proposed* status are proposals until the function exists;
renaming one is a one-word edit here. Internal functions start with a
dot and are not exported.

## How to update

- When a function changes status, change its `:::class` suffix in
  diagram 2 (for example `:::planned` to `:::exists`). Nothing else
  needs to change.
- Add a function as one node line in the right subgraph.
- Diagram 1 lists only the stages. It should change only when the
  architecture changes.

Status classes: `exists` (on `main`), `experimental` (runs on a
throwaway branch, not mergeable), `blocked` (needs a UniDec release
with the upstream PRs), `planned` (MVP, not started), `later` (after
the MVP).

## 1. Pipeline overview

The stages a spectrum passes through. Which language does the work is
shown in brackets: in Python UniDec only the deconvolution itself runs
in C; everything before and after it is Python, so unidecr ports those
steps to R.

```mermaid
flowchart LR
    IN["Input<br/>Spectra or m/z-intensity"]
    PAR["Parameters<br/>UniDecParam"]
    PRE["Preprocessing<br/>[R, port of Python]"]
    ENG["Deconvolution engine<br/>[UniDec C core via Rcpp]"]
    PK["Peak picking<br/>[R, port of Python]"]
    SC["Scoring: DScore, UniScore<br/>[R, port of Python]"]
    RES["Result object<br/>UniDecResult"]
    PLT["Plots<br/>[ggplot2]"]

    IN --> PRE
    PAR -.-> PRE
    PAR -.-> ENG
    PAR -.-> PK
    PRE --> ENG --> PK --> SC --> RES --> PLT
```

## 2. Functions by group and status

```mermaid
flowchart TB
    subgraph legend["Legend"]
        direction LR
        L1["exists on main"]:::exists
        L2["experimental branch"]:::experimental
        L3["blocked on upstream"]:::blocked
        L4["planned (MVP)"]:::planned
        L5["later phase"]:::later
    end

    subgraph api["User entry point"]
        direction TB
        A1["deconvoluteUniDec(object, param, ..., BPPARAM)<br/>plain function; Spectra, matrix or data.frame"]:::exists
        A2["combineScans(object, f, mzBinSize, FUN)<br/>optional, before A1: one spectrum per sample"]:::exists
    end

    subgraph params["Parameters"]
        direction TB
        P1["UniDecParam(...)<br/>S4 class (ProtGenerics Param),<br/>constructor, validity, show"]:::exists
        P2["readUniDecConfig(file)<br/>config.dat to UniDecParam"]:::exists
        P3["writeUniDecConfig(object, file)<br/>UniDecParam to config.dat"]:::exists
        P5["suggestPeakWidth(object, param)<br/>UniDec's automatic peak width,<br/>with a check of the fit"]:::exists
        P6["presetUniDecParam(preset, ...)<br/>UniDec's Presets menu"]:::exists
        P4[".paramToConfig / .configToParam<br/>UniDecParam to and from keywords"]:::exists
    end

    subgraph prep["Preprocessing (port of Python tools.dataprep)"]
        direction TB
        R0["preprocessUniDec(Spectra, param)<br/>lazy, via addProcessing()"]:::exists
        R00[".preprocessUniDec(x, config)<br/>runs the steps below in order"]:::exists
        R1[".cropMz"]:::exists
        R1b[".smashMz"]:::exists
        R2[".correctDetectorEfficiency"]:::exists
        R3[".smoothIntensity<br/>method: UniDec Gaussian or MsCoreUtils"]:::exists
        R4[".linearizeMz<br/>linflag 0 to 4"]:::exists
        R5[".subtractBackground<br/>UniDec subtypes 0 to 3"]:::exists
        R5b[".subtractBackground<br/>subtypes 4, 5; MsCoreUtils methods"]:::exists
        R6[".reduceData<br/>negative reductionpercent: peak detection"]:::exists
        R7[".normalizeIntensity"]:::exists
        R8[".thresholdIntensity"]:::exists
        R9[".removeMiddleZeros<br/>.removeDuplicateMz"]:::exists
        H1[".gaussianFilter1d<br/>port of SciPy, used by R3 and R5"]:::exists
        H2[".readUniDecConfig(file)"]:::exists
        R0 --> R00 --> R1 --> R1b --> R2 --> R3 --> R4 --> R5 --> R6 --> R7 --> R8 --> R9
    end

    subgraph engine["Engine binding (src/, Rcpp)"]
        direction TB
        E1[".writeUniDecConfig(list, file)<br/>keywords to config file"]:::exists
        E2[".runUniDecCore(mz, intensity, config)<br/>run_unidec_core via .udRunCore"]:::exists
        E3[".trimMassAxis<br/>as the UniDec CLI writer"]:::planned
        E1 --> E2 --> E3
    end

    subgraph peaks["Peak picking (port of Python peakdetect)"]
        direction TB
        K1[".pickPeaks(x, method)<br/>unidec (default) or localMaxima"]:::exists
        K2[".normalizePeaks"]:::exists
        K3[".peaksFwhm"]:::exists
        K4[".measurePeaks<br/>area, centroid, average charge,<br/>spread between charge states"]:::exists
        K1 --> K2 --> K3 --> K4
    end

    subgraph scores["Scoring (port of Python engine.dscore)"]
        direction TB
        S1[".uscore  .mscore<br/>.csscore  .fscore"]:::exists
        S2[".scorePeaks<br/>DScore per peak, UniScore"]:::exists
        S1 --> S2
    end

    subgraph run["Whole workflow (internal)"]
        direction TB
        W1[".runUniDec(x, config, peakMethod, smoothMethod, backgroundMethod)<br/>preprocess, core, peaks, scores"]:::exists
    end

    subgraph result["Result object and accessors"]
        direction TB
        O1["UniDecResult()<br/>S4 class, constructor, provenance,<br/>length, [, show, spectra()"]:::exists
        O2["processedSpectra()"]:::exists
        O3["massSpectra(result, type)<br/>profile or centroided Spectra"]:::exists
        O4["massPeaks()<br/>DataFrame of peaks and scores"]:::exists
        O5["rSquared()  uniScore()  failures()  param()"]:::exists
        O6["fitted()<br/>stats generic"]:::exists
        O7["pickPeaks(result, param)<br/>re-pick and re-score"]:::exists
    end

    subgraph samples["Across samples (port of MetaUniDec)"]
        direction TB
        Q1["quantify(result, masses)<br/>SummarizedExperiment, species by samples"]:::exists
        Q2[".sumMasses  .pooledPeaks<br/>pick once on the sum"]:::exists
        Q3[".massHeights<br/>height or local maximum"]:::exists
        Q4[".massAreas<br/>as in massPeaks()"]:::exists
        Q2 --> Q3 --> Q1
        Q2 --> Q4 --> Q1
    end

    subgraph interpret["Interpretation (port of Python Mass and Oligomer Tools)"]
        direction TB
        I1["matchSpecies(object, species, tolerance)<br/>peaks to combinations of building blocks"]:::exists
        I2["matchShifts(object, shifts, tolerance)<br/>differences between peaks to known shifts"]:::exists
        I3[".massCombinations<br/>.rankMatches<br/>.bestMatches  .allMatches"]:::exists
        I1 --> I3
        I2 --> I3
    end

    subgraph plots["Plots (ggplot2)"]
        direction TB
        G1["plotUniDec(result)<br/>overview, facets"]:::exists
        G2["plotMassSpectrum()"]:::exists
        G3["plotFit()<br/>data vs fit in m/z"]:::exists
        G4["plotChargeStates()<br/>mass by charge"]:::exists
        G5["plotMassPeaks()"]:::exists
        G6["plotChargeLadder()<br/>charge states on the m/z spectrum"]:::exists
        G7["plotStacked()<br/>a series on one axis"]:::exists
    end

    subgraph utils["Utilities and attribution"]
        direction TB
        U3["citation('unidecr')<br/>inst/CITATION"]:::exists
        U4["unidecVersion()<br/>pinned UniDec tag"]:::planned
        U5[".onAttach<br/>suppressible citation message"]:::planned
        U6[".parityRun(raw, config)<br/>test hook"]:::exists
        U7[".parityPreprocess(raw, config)<br/>test hook"]:::exists
    end

    subgraph dev["Developer tooling (not in the package)"]
        direction TB
        D1["tools/sync_unidec.R tag<br/>and --check in CI"]:::exists
        D2["tools/parity/make_references.py"]:::exists
        D3["R CMD check CI<br/>Linux, macOS, Windows"]:::exists
        D4["tests/testthat/test-parity.R<br/>5 spectra, all steps"]:::exists
        D5["tests/testthat/test-parity-quantify.R<br/>quantify() against MetaUniDec"]:::exists
    end

    subgraph future["After the MVP"]
        direction TB
        F1["deconvoluteUniDec(MsExperiment, param)<br/>with the cross-sample features"]:::later
        F2["LC-MS, UniChrom-like"]:::later
        F3["IM-MS"]:::later
        F4["autotune<br/>RunAutotune in C"]:::later
        F5["OpenMP in the core<br/>after a benchmark"]:::later
    end

    api --> prep --> engine --> peaks --> scores --> result --> plots
    result --> samples
    params -.-> api
    result --> interpret --> plots

    classDef exists fill:#c8e6c9,stroke:#2e7d32,color:#1b1b1b
    classDef experimental fill:#fff3c4,stroke:#b28704,color:#1b1b1b
    classDef blocked fill:#ffd6cc,stroke:#c62828,color:#1b1b1b
    classDef planned fill:#ffffff,stroke:#1565c0,color:#1b1b1b
    classDef later fill:#eeeeee,stroke:#9e9e9e,color:#757575,stroke-dasharray:4 3
```

## Notes on the proposed names

- `deconvoluteUniDec(object, param)` takes the data first and all
  settings in a parameter object, as in xcms
  (`findChromPeaks(object, param)`). It is a plain function that checks
  the class of its inputs, not an S4 generic: the package has one
  deconvolution engine, and a generic called `deconvoluteUniDec()` would clash
  with the function of that name in granulator.
- `peaks()`, `smooth()`, `bin()`, `filterMzRange()` and
  `filterIntensity()` are generics in ProtGenerics. unidecr reuses
  `peaks()` as an accessor. The preprocessing steps stay internal
  ports of UniDec's own algorithms, because parity needs UniDec's exact
  smoothing, linearisation and background subtraction rather than the
  MsCoreUtils variants.
- `.runUniDecCore()` (R) checks its arguments and calls `.udRunCore()`
  (C++, `src/unidec_core.cpp`), which stops before the core runs if the
  spectrum is too dense for the core's peak shape table. The
  configuration is a UniDec config
  file or a named list of its keywords, written to a temporary file and
  read by UniDec's own `LoadConfig()`; a `UniDecParam` class will later
  produce that list. The vendored core is a development commit pinned
  by hand until a public release contains the R shim and the
  HDF5-free build.
