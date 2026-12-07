#!/usr/bin/env Rscript
##
## sync_unidec.R: copy a pinned UniDec release into src/unidec/
##
## This script is the only supported way to change the contents of
## src/unidec/ (see DECISIONS.md, D-004). It fetches the sources of
## one tagged UniDec release from GitHub, copies a fixed list of C
## sources and headers, and records provenance in src/unidec/UPSTREAM.
## It never applies local patches: changes to UniDec go upstream.
##
## Usage (run from the package root):
##
##     Rscript tools/sync_unidec.R <tag>      # vendor release <tag>
##     Rscript tools/sync_unidec.R --check    # verify src/unidec/ is clean
##
## While src/unidec/UPSTREAM says "Mode: manual" (a hand-copied
## development commit, D-018), syncing a tag needs --force.
##
## Example:
##
##     Rscript tools/sync_unidec.R v.9.0.2
##
## Requirements: R, git >= 2.27, network access to github.com, and
## either R >= 4.5 (tools::sha256sum) or the digest package.

## ---- Configuration -------------------------------------------------------

UPSTREAM_REPO <- "https://github.com/michaelmarty/UniDec"
UPSTREAM_DIR <- "unidec/src"
DEST <- file.path("src", "unidec")

## Files we manage ourselves inside src/unidec/; never touched by a sync.
OWN_FILES <- c("README.md", "UPSTREAM")

## Fixed list of upstream files, relative to UPSTREAM_DIR. This is the
## link closure of the conventional 1D engine: every object needed to
## resolve SetDefaultConfig(), InitInputs(), PostImport(), SetupZtab()
## and run_unidec_core() (udmain.c), plus the headers they include.
## Deliberately excluded: UniDec.c (command-line main()), IM, CD, Meta,
## UniChrom, UD_charge and UD_conv (later scope), build scripts,
## prebuilt libraries, rcpp_unidec.cpp (demo bindings; our own wrappers
## live in src/*.cpp) and udinterface.cpp/.hpp (do not compile as
## released; see tools/README.md).
UNIDEC_FILES <- c(
    "udmain.c", "udmain.h",
    "udstruct.c", "udstruct.h",
    "udcore.c", "udcore.h",
    "udtools.c", "udtools.h",
    "udio.c", "udio.h",
    "h5io.c", "h5io.h",
    "UD_score.c", "UD_score.h",
    "UD_analysis.c", "UD_analysis.h",
    "UD_dataproc.c", "UD_dataproc.h"
)

## The upstream license travels with the code (UniDec clause 1).
LICENSE_FILE <- "LICENSE"

## Bioconductor limits: no single file above 5 MB, source package below
## 10 MB. We warn well before the package-level limit.
MAX_FILE_BYTES <- 5 * 1024^2
WARN_TOTAL_BYTES <- 2 * 1024^2

## ---- Helpers --------------------------------------------------------------

.sha256 <- function(paths) {
    if (exists("sha256sum", envir = asNamespace("tools"))) {
        res <- tools::sha256sum(paths)
    } else if (requireNamespace("digest", quietly = TRUE)) {
        res <- vapply(paths, function(p)
            digest::digest(file = p, algo = "sha256"), character(1))
    } else {
        stop("Need R >= 4.5 (tools::sha256sum) or the 'digest' package.")
    }
    unname(res)
}

.readUpstream <- function() {
    f <- file.path(DEST, "UPSTREAM")
    if (!file.exists(f))
        return(NULL)
    read.dcf(f, all = TRUE, keep.white = "Files")
}

## Parse the "Files" field: one "<sha256>  <name>" pair per line.
.manifest <- function(up) {
    lines <- trimws(strsplit(up$Files, "\n", fixed = TRUE)[[1]])
    lines <- lines[nzchar(lines)]
    parts <- strsplit(lines, "[[:space:]]+")
    stats::setNames(vapply(parts, `[`, character(1), 1),
        vapply(parts, `[`, character(1), 2))
}

## Return a character vector of problems; empty when src/unidec/ is
## exactly what the last sync wrote.
.checkClean <- function() {
    up <- .readUpstream()
    if (is.null(up))
        return(character())
    expected <- .manifest(up)
    present <- setdiff(list.files(DEST, all.files = TRUE, no.. = TRUE),
        OWN_FILES)
    problems <- character()
    extra <- setdiff(present, names(expected))
    if (length(extra))
        problems <- c(problems, paste("not from upstream:", extra))
    missing <- setdiff(names(expected), present)
    if (length(missing))
        problems <- c(problems, paste("missing:", missing))
    common <- intersect(names(expected), present)
    if (length(common)) {
        actual <- .sha256(file.path(DEST, common))
        changed <- common[actual != expected[common]]
        if (length(changed))
            problems <- c(problems, paste("modified:", changed))
    }
    problems
}

## Fetch only unidec/src/ and the license of one tag: a shallow,
## blob-less, sparse clone downloads a few hundred kB instead of the
## whole repository (which contains installers and binaries).
.fetch <- function(tag) {
    tmp <- tempfile("unidec-")
    git <- function(...) {
        status <- system2("git", c(...), stdout = FALSE, stderr = FALSE)
        if (status != 0L)
            stop("git ", paste(c(...), collapse = " "), " failed")
    }
    ## Only release tags may be vendored, never a moving branch.
    ref <- system2("git", c("ls-remote", "--tags", UPSTREAM_REPO,
        paste0("refs/tags/", tag)), stdout = TRUE)
    if (!length(ref))
        stop("'", tag, "' is not a tag of ", UPSTREAM_REPO)
    message("Fetching UniDec ", tag, " from ", UPSTREAM_REPO)
    git("clone", "--quiet", "--depth", "1", "--filter=blob:none",
        "--no-checkout", "--branch", tag, UPSTREAM_REPO, tmp)
    git("-C", tmp, "sparse-checkout", "set", "--no-cone",
        paste0("/", UPSTREAM_DIR, "/"), paste0("/", LICENSE_FILE))
    git("-C", tmp, "checkout", "--quiet")
    commit <- system2("git", c("-C", tmp, "rev-parse", "HEAD"),
        stdout = TRUE)
    list(root = tmp, commit = commit)
}

## ---- Commands -------------------------------------------------------------

check <- function() {
    problems <- .checkClean()
    if (length(problems)) {
        message("src/unidec/ differs from src/unidec/UPSTREAM:\n  ",
            paste(problems, collapse = "\n  "))
        quit(status = 1)
    }
    up <- .readUpstream()
    pin <- if (is.null(up)) "" else if ("Tag" %in% colnames(up))
        paste0(" (UniDec ", up[, "Tag"], ")")
    else paste0(" (", basename(up[, "Repository"]), " ",
        substr(up[, "Commit"], 1, 7), ", pinned by hand)")
    message("src/unidec/ is clean", pin)
}

sync <- function(tag, force = FALSE) {
    if (!file.exists("DESCRIPTION") || !dir.exists(DEST))
        stop("Run this script from the package root.")
    up <- .readUpstream()
    if (!is.null(up) && identical(unname(up[, "Mode"]), "manual") &&
        !force)
        stop("src/unidec/ is pinned by hand to a development commit ",
            "(see src/unidec/UPSTREAM and DECISIONS.md, D-018); ",
            "automated sync is paused.\nRe-run with --force to replace ",
            "it with release ", tag, ".")
    problems <- .checkClean()
    if (length(problems))
        stop("Refusing to sync: src/unidec/ has local changes.\n  ",
            paste(problems, collapse = "\n  "),
            "\nChanges to UniDec belong upstream; restore the files ",
            "with git before syncing.")

    fetched <- .fetch(tag)
    root <- fetched$root
    commit <- fetched$commit
    srcdir <- file.path(root, UPSTREAM_DIR)
    wanted <- c(UNIDEC_FILES, LICENSE_FILE)
    from <- c(file.path(srcdir, UNIDEC_FILES), file.path(root, LICENSE_FILE))
    absent <- wanted[!file.exists(from)]
    if (length(absent))
        stop("Not in UniDec ", tag, ": ", paste(absent, collapse = ", "),
            "\nUpdate UNIDEC_FILES in tools/sync_unidec.R.")

    sizes <- file.size(from)
    if (any(sizes > MAX_FILE_BYTES))
        stop("File above the Bioconductor 5 MB limit: ",
            paste(wanted[sizes > MAX_FILE_BYTES], collapse = ", "))

    ## Replace everything except our own files.
    old <- setdiff(list.files(DEST, all.files = TRUE, no.. = TRUE),
        OWN_FILES)
    unlink(file.path(DEST, old))
    ok <- file.copy(from, file.path(DEST, wanted), overwrite = TRUE)
    if (!all(ok))
        stop("Copy failed: ", paste(wanted[!ok], collapse = ", "))

    sums <- .sha256(file.path(DEST, wanted))
    up <- c(
        Note = "Written by tools/sync_unidec.R; do not edit by hand.",
        Repository = UPSTREAM_REPO,
        Tag = tag,
        Commit = commit,
        Path = UPSTREAM_DIR,
        License = paste("Modified BSD with citation clause, see",
            "src/unidec/LICENSE"),
        Synced = format(Sys.Date()),
        Script = "tools/sync_unidec.R",
        Files = paste0("\n", paste0(sums, "  ", wanted, collapse = "\n"))
    )
    write.dcf(as.data.frame(t(up)), file.path(DEST, "UPSTREAM"),
        keep.white = "Files", width = 72)

    total <- sum(sizes)
    message(sprintf("Vendored %d files from UniDec %s (%s), %.0f kB.",
        length(wanted), tag, substr(commit, 1, 7), total / 1024))
    if (total > WARN_TOTAL_BYTES)
        warning("Vendored sources exceed 2 MB; check the 10 MB ",
            "Bioconductor source package limit.")
    message("Next: review 'git diff src/unidec', then commit with the ",
        "trailer\n  Code copied from: UniDec ", tag)
}

## ---- Main -----------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
force <- "--force" %in% args
args <- setdiff(args, "--force")
if (length(args) != 1L || args %in% c("-h", "--help")) {
    message("Usage: Rscript tools/sync_unidec.R <tag> [--force] | --check")
    quit(status = if (length(args) == 1L) 0 else 2)
}
if (identical(args, "--check")) check() else sync(args, force = force)
