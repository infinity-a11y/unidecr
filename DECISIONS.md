Decision log — unidecr

Canonical copy: DECISIONS.md in the repo root. This Project file is a mirror; when they differ, the repo wins. Newest entries first. Status is one of Accepted, Proposed, or Superseded by D-xxx. Never edit an old entry's decision; add a new entry that supersedes it.

D-011 · 2026-12-02 · Vendored file set and sync mechanics · Proposed

Decision: src/unidec/ holds the link closure of the 1D engine (udmain, udstruct, udcore, udtools, udio, h5io, UD_score, UD_analysis, UD_dataproc; 18 files, plus UniDec's LICENSE), copied by tools/sync_unidec.R <tag> through a shallow, sparse git clone of that release tag. src/unidec/UPSTREAM records tag, commit and a SHA-256 sum per file; `sync_unidec.R --check` runs in CI and fails on any hand edit. udinterface.cpp/.hpp and rcpp_unidec.cpp are not vendored; our own src/ bridge reproduces their call path. The vendored files are not compiled until the upstream HDF5-free flag and R shim exist. First pin: v.9.0.2 (latest tag, 2026-11-13, commit d2630ed), provisional until a release that builds inside R exists. Rationale: smallest set that links (about 270 kB, far below Bioconductor limits); checksums make "no local patches" verifiable; a sparse clone needs no GitHub API and fetches only unidec/src; udinterface.cpp does not compile as released (four-argument declaration, five-argument call; unneeded Rcpp include). Rejected: whole unidec/src/ (IM, CD, UniChrom, build scripts and a prebuilt .so); GitHub tarball download (pulls the whole repository); vendoring udinterface.cpp with a local fix (violates D-004). CLAUDE.md: no.

D-010 · 2026-12-02 · Locate FFTW with a hand-written configure · Accepted

Decision: a POSIX configure (FFTW_CFLAGS/FFTW_LIBS, then pkg-config fftw3f, then -lfftw3f, with a link test) writes src/Makevars. Windows uses Makevars.win with the libfftw3f from Rtools. Rationale: works with Homebrew, Debian and the CRAN macOS libraries; small; pkg-config is what the CRAN macOS maintainer recommends. Rejected: fixed Makevars (fails with Homebrew on arm64); autoconf configure.ac (large generated file, extra tooling). CLAUDE.md: no.

D-008 · 2026-12-02 · Maintainer email and commit identity · Accepted

Decision: the Authors@R maintainer uses a personal email address; commits use the GitHub noreply address and GitHub's "block pushes that expose my email" is on. The developer is always the commit author: no --author override and no Co-Authored-By trailers; AI assistance is disclosed only by the "Assisted-by: Claude" trailer. Rationale: the maintainer address must stay valid for the life of the package, independent of any employer, and match the Bioconductor support-site and bioc-devel registration; the noreply address cannot receive build notices. Rejected: a work address (ties the package to an employer); noreply as maintainer; Claude as co-author. CLAUDE.md: yes.

D-007 · 2026-12-02 · Decision log lives in the repo · Accepted

Decision: DECISIONS.md in the repo root is the canonical decision log (newest first, excluded via .Rbuildignore). The claude.ai Project keeps a mirror. CLAUDE.md stays short and points here. Rationale: versioned with the code (git records who changed what and when); readable by Claude Code sessions; travels with the repo. Rejected: Project knowledge file only (invisible to Claude Code and collaborators); Claude Doc (not versioned with the code). CLAUDE.md: yes (pointer).

D-006 · 2026-12-02 · License: GPL-3 · Accepted

Decision: the package is licensed GPL-3. Vendored UniDec code keeps its modified BSD license; inst/COPYRIGHTS lists UniDec (BSD-mod; University of Oxford, Arizona Board of Regents, The University of Texas at Austin) and FFTW (GPL-2-or-later, linked as a system library). UniDec clause 4 is met via citation(), README, vignette and a suppressible packageStartupMessage(). SystemRequirements: fftw3 (single precision). Rationale: the core links FFTW (udcore.c, fftwf_*), which requires a GPL license; FFTW is GPL-2-or-later, so GPL-3 is allowed; GPL-3 section 7(b) permits attribution terms, which accommodates UniDec's clause 4 more cleanly than GPL-2. Rejected: GPL (>= 2) (clause 4 sits uneasily with GPL-2); Artistic-2.0 or other non-GPL licenses (incompatible with linking FFTW); non-free FFTW license (cost); replacing FFTW (parity risk). CLAUDE.md: yes.

D-004 · 2026-12-02 · Separate repo with vendored, pinned UniDec sources · Proposed

Decision: unidecr is its own repository. UniDec C sources are copied into src/unidec/, pinned to a UniDec release tag recorded in src/unidec/UPSTREAM, and refreshed only by tools/sync_unidec.R (fixed file list, no binaries, no local patches). Upstream UniDec receives PRs for an R-compat shim (UD_PRINT/UD_ABORT -> Rprintf/Rf_error under -DUNIDEC_R), an HDF5-free 1D build flag, moving the Rcpp include out of udinterface.cpp, and a documented C API. Rationale: Bioconductor needs a self-contained top-level package with its own versioning; scripted sync keeps engine updates to one command plus CI parity tests; the shim removes per-release manual patching of ~90 exit() calls. Rejected: package as a subfolder of the UniDec repo (Bioconductor and build-system friction); git submodule (not self-contained); linking a prebuilt unideclib DLL (not installable from source). CLAUDE.md: yes.

D-003 · 2026-12-02 · Bindings via Rcpp, starting from UniDec's Rcpp prototype · Accepted

Decision: bind the C core with Rcpp, reusing the call path in UniDec's rcpp_unidec.cpp and udinterface.cpp/.hpp (SetDefaultConfig -> InputVec -> RunDeconvolution -> DeconVec). Rwrapper.R is a demo only and is not reused. Rationale: UniDec's interface layer is already C++; Bioconductor recommends Rcpp for C++ integration. Rejected: plain .Call rewrite (extra work, no benefit). CLAUDE.md: yes.

D-002 · 2026-11-30 · Package name "unidecr" · Proposed

Decision: working name unidecr. Alternatives: UniDecR, MsUniDec. Rationale: reads as "UniDec for R", keeps the UniDec attribution, free on CRAN, Bioconductor and r-universe (checked 2026-11-30); the Ms prefix is not required by RforMassSpectrometry. Rejected: unidec (confusion with the Python package); unbranded names (lose the citation link). CLAUDE.md: yes (open item).

D-001 · 2026-11-30 · Wrap the C core; Spectra-compatible; Bioconductor · Accepted

Decision: wrap UniDec's C core rather than reimplement it. Input: Spectra objects or plain m/z-intensity data; no vendor readers. MVP: conventional 1D UniDec (preprocessing, deconvolution, peak picking, UniScore/DScore), Spectra integration, ggplot2 plots. Validation: numerical parity with Python UniDec of the same tag, in CI. Distribution: Bioconductor, r-universe for development builds. Rationale: parity with UniDec and its future improvements; no general charge-state deconvolution exists in R; Spectra is the RforMassSpectrometry standard. Rejected: pure-R port (parity risk, duplicate maintenance); reticulate wrapper of Python UniDec (Python runtime, memory copies; kept as the benchmark baseline). CLAUDE.md: yes.