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
  architecture changes (then also add an entry to `DECISIONS.md`).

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
        A1["deconvolute(object, param)<br/>methods: Spectra, matrix, data.frame"]:::planned
    end

    subgraph params["Parameters"]
        direction TB
        P1["UniDecParam(...)<br/>S4 class + constructor"]:::planned
        P2["readUniDecConfig(file)<br/>config.dat to UniDecParam"]:::planned
        P3["writeUniDecConfig(param, file)"]:::later
    end

    subgraph prep["Preprocessing (port of Python tools.dataprep)"]
        direction TB
        R0["preprocessUniDec(object, param)<br/>public entry point"]:::planned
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
        K1 --> K2 --> K3
    end

    subgraph scores["Scoring (port of Python engine.dscore)"]
        direction TB
        S1[".uscore  .mscore<br/>.csscore  .fscore"]:::exists
        S2[".scorePeaks<br/>DScore per peak, UniScore"]:::exists
        S1 --> S2
    end

    subgraph run["Whole workflow (internal)"]
        direction TB
        W1[".runUniDec(x, config, peakMethod)<br/>preprocess, core, peaks, scores"]:::exists
    end

    subgraph result["Result object and accessors"]
        direction TB
        O1["UniDecResult()<br/>S4 class + constructor"]:::planned
        O2["massDistribution()"]:::planned
        O3["peaks()<br/>ProtGenerics generic"]:::planned
        O4["fitted()<br/>stats generic"]:::planned
        O5["rSquared()  uniScore()"]:::planned
        O6["as(result, 'Spectra')"]:::planned
    end

    subgraph plots["Plots (ggplot2)"]
        direction TB
        G1["plotUniDec(result)<br/>overview panel"]:::planned
        G2["plotMassDistribution()"]:::planned
        G3["plotFit()<br/>data vs fit in m/z"]:::planned
        G4["plotMzGrid()<br/>m/z by charge"]:::later
    end

    subgraph utils["Utilities and attribution"]
        direction TB
        U1["fftwVersion()"]:::exists
        U2["unidecrVersion()<br/>toolchain stub, to be removed"]:::exists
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
    end

    subgraph future["After the MVP"]
        direction TB
        F1["batch, MetaUniDec-like"]:::later
        F2["LC-MS, UniChrom-like"]:::later
        F3["IM-MS"]:::later
        F4["autotune<br/>RunAutotune in C"]:::later
    end

    api --> prep --> engine --> peaks --> scores --> result --> plots
    params -.-> api

    classDef exists fill:#c8e6c9,stroke:#2e7d32,color:#1b1b1b
    classDef experimental fill:#fff3c4,stroke:#b28704,color:#1b1b1b
    classDef blocked fill:#ffd6cc,stroke:#c62828,color:#1b1b1b
    classDef planned fill:#ffffff,stroke:#1565c0,color:#1b1b1b
    classDef later fill:#eeeeee,stroke:#9e9e9e,color:#757575,stroke-dasharray:4 3
```

## Notes on the proposed names

- `deconvolute(object, param)` follows the xcms pattern
  (`findChromPeaks(object, param)`): the parameter class selects the
  method, which leaves room for other parameter classes later (batch,
  IM-MS). Alternative: `unidec(object, ...)`.
- `peaks()`, `smooth()`, `bin()`, `filterMzRange()` and
  `filterIntensity()` are generics in ProtGenerics. unidecr reuses
  `peaks()` as an accessor. The preprocessing steps stay internal
  ports of UniDec's own algorithms, because parity needs UniDec's exact
  smoothing, linearisation and background subtraction rather than the
  MsCoreUtils variants.
- `.runUniDecCore()` (R) checks its arguments and calls `.udRunCore()`
  (C++, `src/unidec_core.cpp`). The configuration is a UniDec config
  file or a named list of its keywords, written to a temporary file and
  read by UniDec's own `LoadConfig()`; a `UniDecParam` class will later
  produce that list. The vendored core is a development commit pinned
  by hand (D-018) until a public release contains the R shim and the
  HDF5-free build.
