## UniDecParam: the parameter object of the UniDec workflow.
##
## One flat class holds every setting of the conventional 1D workflow:
## preprocessing, deconvolution and peak picking. Everyday settings have
## descriptive names (chargeRange, massRange, peakWidth, ...); rarely
## used expert settings keep UniDec's keyword in camelCase (zzSig, pSig,
## suppressionTopN, ...). .UNIDEC_PARAM_MAP below lists every slot with
## its UniDec keyword(s). Defaults are those of Python UniDec v.9.0.2
## (unidec/modules/unidecstructure.py, default_decon_params()), which
## writes every keyword to the configuration file it hands its C core.

## Map of slots to UniDec keywords. Range slots map to two keywords
## (lower, upper). `group` orders show() and the help page.
.UNIDEC_PARAM_MAP <- data.frame(
    slot = c(
        ## preprocessing
        "mzRange", "smashList", "detectorEffVa", "smoothWidth",
        "smoothMethod", "mzBinSize", "linFlag", "backgroundType",
        "backgroundWidth", "backgroundMethod", "reductionPercent",
        "normalizeData", "intensityThreshold",
        ## deconvolution
        "chargeRange", "massRange", "massBinSize", "peakWidth",
        "peakShape", "iterations", "adductMass", "zzSig", "pSig", "beta",
        "mSig", "mOlig", "mtabSig", "zpsFn", "suppressionTopN",
        "suppressionTopX", "suppressionPercent", "suppressionStartIt",
        "suppressionHarmonic", "suppressionSatellite", "aggressive",
        "rawFlag", "rescaleNewBlur", "nativeZRange", "poolFlag",
        "noiseFlag", "baselineFlag", "orbiMode", "filterWidth",
        "zeroLog", "variablePw", "minRatio",
        ## peaks
        "peakMethod", "peakWindow", "peakThreshold", "normThresh",
        "peakNorm", "integrationRange", "halfWindowSize", "noise", "snr",
        "k"),
    keyword = c(
        "minmz maxmz", "smashlist", "detectoreffva", "smooth", "",
        "mzbins", "linflag", "subtype", "subbuff", "",
        "reductionpercent", "datanorm", "intthresh",
        "startz endz", "masslb massub", "massbins", "mzsig", "psfun",
        "numit", "adductmass", "zzsig", "psig", "beta", "msig", "molig",
        "mtabsig", "psfunz", "suppression_topn", "suppression_topx",
        "suppression_percent", "suppression_startit",
        "suppression_harmonic", "suppression_satellite", "aggressive",
        "rawflag", "rescale_newblur", "nativezlb nativezub", "poolflag",
        "noiseflag", "baselineflag", "orbimode", "filterwidth",
        "zerolog", "variablepw", "minratio",
        "", "peakwindow", "peakthresh", "normthresh", "peaknorm",
        "integratelb integrateub", "", "", "", ""),
    group = rep(c("preprocessing", "deconvolution", "peaks"),
        c(13L, 32L, 10L)),
    stringsAsFactors = FALSE)

## Allowed values of the method and shape settings.
.SMOOTH_METHODS <- c("unidec", "MovingAverage", "WeightedMovingAverage",
    "SavitzkyGolay")
.BACKGROUND_METHODS <- c("unidec", "SNIP", "TopHat", "ConvexHull",
    "median")
.PEAK_METHODS <- c("unidec", "localMaxima")
.PEAK_SHAPES <- c("gaussian", "lorentzian", "splitGaussianLorentzian")

#' Parameters of the UniDec workflow
#'
#' @description
#'
#' `UniDecParam` holds every setting of a conventional (1D) UniDec run:
#' preprocessing of the spectrum, deconvolution and peak picking. Its
#' defaults are those of Python UniDec (version 9.0.2), so
#' `UniDecParam()` without arguments gives UniDec's default settings.
#'
#' `readUniDecConfig()` reads a configuration file written by UniDec
#' (`_conf.dat`) into a `UniDecParam`, so that settings from a UniDec
#' session can be reused in R. Settings given in `...` replace those of
#' the file. A mass list (keyword `mfile`) and manual charge assignments
#' (`manualfile`) are not supported; a warning says when the file names
#' one, because the result then differs from UniDec's.
#'
#' `writeUniDecConfig()` does the reverse: it writes a `UniDecParam` as
#' a UniDec configuration file, so that settings chosen in R can be
#' opened in UniDec (GUI or Python) or kept next to the data. The file
#' holds every UniDec keyword that unidecr sets. UniDec knows only its
#' own methods, so the method settings (`smoothMethod`,
#' `backgroundMethod`, `peakMethod` and the settings of the
#' `"localMaxima"` peak method) are not written; a warning says when a
#' method other than `"unidec"` is set, because UniDec would then give
#' a different result. `smashList` is not written either, because
#' UniDec does not keep it in its configuration file.
#'
#' Everyday settings have descriptive names. Settings that are rarely
#' changed keep the name of their UniDec keyword in camelCase (for
#' example `zzSig` for `zzsig`). The table in section *UniDec keywords*
#' lists the UniDec keyword of every setting.
#'
#' @section Preprocessing:
#'
#' Applied to the spectrum in this order, as in UniDec:
#'
#' - `mzRange`: `numeric(2)`, the m/z range to keep. `NA` keeps the data
#'   up to that end. Default `c(NA, NA)`.
#' - `smashList`: two-column `numeric` matrix of m/z window centres and
#'   half-widths whose intensities are set to 0. Default: none.
#' - `detectorEffVa`: `numeric(1)`, acceleration voltage for the
#'   detector-efficiency correction of TOF data; 0 (default) switches it
#'   off.
#' - `smoothWidth`: `numeric(1)`, width of the smoothing; for the UniDec
#'   method the standard deviation of a Gaussian in data points, for the
#'   other methods the half window size in points (rounded; at least 2
#'   for `"SavitzkyGolay"`). 0 (default) switches smoothing off.
#' - `smoothMethod`: `character(1)`, `"unidec"` (default, Gaussian
#'   filter as in UniDec), `"MovingAverage"`, `"WeightedMovingAverage"`
#'   or `"SavitzkyGolay"` (from [MsCoreUtils::smooth()]).
#' - `mzBinSize`: `numeric(1)`, bin size for putting the spectrum on a
#'   regular m/z axis; 0 (default) switches this off. In m/z units,
#'   except with `linFlag` 2 (the default), where it is the number of
#'   data points to merge.
#' - `linFlag`: `integer(1)`, how the m/z axis is made regular: 0 linear
#'   axis, 1 constant resolution, 2 (default) merge points without a new
#'   axis, 3 linear interpolation, 4 constant-resolution interpolation.
#' - `backgroundType`: `integer(1)`, UniDec's background subtraction
#'   type 0 to 5 (default 2, a curved minimum filter).
#' - `backgroundWidth`: `numeric(1)`, width of the background
#'   subtraction; 0 (default) switches it off. For the UniDec method its
#'   meaning depends on `backgroundType`; for `"SNIP"` it is the number of
#'   iterations, for `"TopHat"` and `"median"` the half window size in
#'   points (rounded); `"ConvexHull"` only needs it to be non-zero.
#' - `backgroundMethod`: `character(1)`, `"unidec"` (default) or a
#'   baseline method of [MsCoreUtils::estimateBaseline()]: `"SNIP"`,
#'   `"TopHat"`, `"ConvexHull"`, `"median"`.
#' - `reductionPercent`: `numeric(1)`, set the lowest percentage of data
#'   points to 0; a negative value keeps only local maxima within that
#'   many points instead. Default 0.
#' - `normalizeData`: `logical(1)`, scale the spectrum to a maximum of 1.
#'   Default `TRUE`.
#' - `intensityThreshold`: `numeric(1)`, intensities below it are set to
#'   0. Default 0.
#'
#' @section Deconvolution:
#'
#' - `chargeRange`: `integer(2)`, lowest and highest charge state.
#'   Default `c(1, 50)`. UniDec keeps only signal that is supported by
#'   neighbouring charge states, so give a range of several charges.
#' - `massRange`: `numeric(2)`, lowest and highest mass (Da). Default
#'   `c(5000, 500000)`.
#' - `massBinSize`: `numeric(1)`, mass bin size (Da). Default 10.
#' - `peakWidth`: `numeric(1)`, full width at half maximum of a peak in
#'   m/z. Default 0.85. [suggestPeakWidth()] estimates it from the data.
#' - `peakShape`: `character(1)`, `"gaussian"` (default), `"lorentzian"`
#'   or `"splitGaussianLorentzian"`.
#' - `iterations`: `integer(1)`, maximum number of iterations. Default
#'   100.
#' - `adductMass`: `numeric(1)`, mass of the charge carrier (Da).
#'   Default 1.007276467 (a proton gained, positive mode). For negative
#'   mode, where ions have lost protons, set it to -1.007276467.
#'   [deconvoluteUniDec()] warns if its sign does not fit the polarity stored
#'   in the spectra; it never changes the sign itself.
#'
#' Expert settings, with UniDec's defaults: `zzSig` (1, charge
#' smoothing width), `pSig` (1, point smoothing width), `beta` (0,
#' softmax), `mSig` (0, mass smoothing width), `mOlig` (0, mass
#' smoothing spacing, for example a subunit or lipid mass), `mtabSig`
#' (0), `zpsFn` (0), the artefact suppression settings
#' `suppressionTopN` (0), `suppressionTopX` (0), `suppressionPercent`
#' (0), `suppressionStartIt` (3), `suppressionHarmonic` (0) and
#' `suppressionSatellite` (0), `aggressive` (0), `rawFlag` (0, or 1),
#' `rescaleNewBlur` (1), `nativeZRange` (`c(-1000, 1000)`), `poolFlag`
#' (2), `noiseFlag` (0), `baselineFlag` (1), `orbiMode` (0),
#' `filterWidth` (20), `zeroLog` (-12), `variablePw` (0, the only value
#' supported) and `minRatio` (0). See UniDec's documentation for their meaning.
#'
#' @section Peaks:
#'
#' - `peakMethod`: `character(1)`, `"unidec"` (default, UniDec's peak
#'   detection) or `"localMaxima"` (the method of `Spectra::pickPeaks()`,
#'   based on MsCoreUtils).
#' - `peakWindow`: `numeric(1)`, for the UniDec method the window (Da) in
#'   which a peak must be the highest point. Default 500.
#' - `peakThreshold`: `numeric(1)`, for the UniDec method the minimum
#'   peak height relative to the highest peak. Default 0.1. As in UniDec,
#'   a value above 1 (with `normThresh` 1) is a multiple of a noise level
#'   instead, the 90th percentile of the non-zero intensities.
#' - `normThresh` (1) and `peakNorm` (1): UniDec's peak normalisation
#'   settings; `peakNorm` scales heights and areas alike: 1 sets the
#'   largest to 100, 2 their sum to 100, 0 does not scale areas.
#' - `integrationRange`: `numeric(2)`, the masses over which the area of
#'   a peak is taken, relative to the peak's mass (Da), for example
#'   `c(-200, 200)`. `NA` (default) stands for `peakWindow` on that side,
#'   as in UniDec. Peaks closer together than the range share signal;
#'   choose a range that covers one peak only.
#' - `halfWindowSize` (`2L`), `noise` (`"MAD"` or `"SuperSmoother"`),
#'   `snr` (0) and `k` (`0L`): settings of the `"localMaxima"` method, as
#'   in `Spectra::pickPeaks()`; ignored by the UniDec method.
#'
#' @section UniDec keywords:
#'
#' | Setting | UniDec keyword |
#' | --- | --- |
#' | `mzRange` | `minmz`, `maxmz` |
#' | `smashList` | `smashlist` (with `smashflag`) |
#' | `detectorEffVa` | `detectoreffva` |
#' | `smoothWidth` | `smooth` |
#' | `mzBinSize` | `mzbins` |
#' | `linFlag` | `linflag` |
#' | `backgroundType` | `subtype` |
#' | `backgroundWidth` | `subbuff` |
#' | `reductionPercent` | `reductionpercent` |
#' | `normalizeData` | `datanorm` |
#' | `intensityThreshold` | `intthresh` |
#' | `chargeRange` | `startz`, `endz` |
#' | `massRange` | `masslb`, `massub` |
#' | `massBinSize` | `massbins` |
#' | `peakWidth` | `mzsig` |
#' | `peakShape` | `psfun` (0, 1, 2) |
#' | `iterations` | `numit` |
#' | `adductMass` | `adductmass` |
#' | `zzSig` | `zzsig` |
#' | `pSig` | `psig` |
#' | `beta` | `beta` |
#' | `mSig` | `msig` |
#' | `mOlig` | `molig` |
#' | `mtabSig` | `mtabsig` |
#' | `zpsFn` | `psfunz` (older files: `zpsfn`) |
#' | `suppressionTopN` | `suppression_topn` |
#' | `suppressionTopX` | `suppression_topx` |
#' | `suppressionPercent` | `suppression_percent` |
#' | `suppressionStartIt` | `suppression_startit` |
#' | `suppressionHarmonic` | `suppression_harmonic` |
#' | `suppressionSatellite` | `suppression_satellite` |
#' | `aggressive` | `aggressive` |
#' | `rawFlag` | `rawflag` |
#' | `rescaleNewBlur` | `rescale_newblur` |
#' | `nativeZRange` | `nativezlb`, `nativezub` |
#' | `poolFlag` | `poolflag` |
#' | `noiseFlag` | `noiseflag` |
#' | `baselineFlag` | `baselineflag` |
#' | `orbiMode` | `orbimode` |
#' | `filterWidth` | `filterwidth` |
#' | `zeroLog` | `zerolog` |
#' | `variablePw` | `variablepw` |
#' | `minRatio` | `minratio` |
#' | `peakWindow` | `peakwindow` |
#' | `peakThreshold` | `peakthresh` |
#' | `normThresh` | `normthresh` |
#' | `peakNorm` | `peaknorm` |
#' | `integrationRange` | `integratelb`, `integrateub` |
#'
#' `smoothMethod`, `backgroundMethod`, `peakMethod`, `halfWindowSize`,
#' `noise`, `snr` and `k` have no UniDec keyword: they choose the
#' additional methods that unidecr offers.
#'
#' Ion mobility, charge detection MS and isotope mode are not part of
#' the conventional 1D workflow; `readUniDecConfig()` stops if a file
#' switches them on. UniDec's output types "Fast Profile" and "Fast
#' Centroid" (`rawflag` 2 and 3), which MetaUniDec uses, are read as 0 and
#' 1: the mass distribution is the same, and `keepGrids` of
#' [deconvoluteUniDec()] sets whether the charge state grids are kept.
#'
#' @param mzRange,smashList,detectorEffVa,smoothWidth,smoothMethod See
#'     section *Preprocessing*.
#' @param mzBinSize,linFlag,backgroundType,backgroundWidth See section
#'     *Preprocessing*.
#' @param backgroundMethod,reductionPercent,normalizeData See section
#'     *Preprocessing*.
#' @param intensityThreshold See section *Preprocessing*.
#' @param chargeRange,massRange,massBinSize,peakWidth,peakShape See
#'     section *Deconvolution*.
#' @param iterations,adductMass,zzSig,pSig,beta,mSig,mOlig,mtabSig See
#'     section *Deconvolution*.
#' @param zpsFn,suppressionTopN,suppressionTopX,suppressionPercent See
#'     section *Deconvolution*.
#' @param suppressionStartIt,suppressionHarmonic,suppressionSatellite See
#'     section *Deconvolution*.
#' @param aggressive,rawFlag,rescaleNewBlur,nativeZRange,poolFlag See
#'     section *Deconvolution*.
#' @param noiseFlag,baselineFlag,orbiMode,filterWidth,zeroLog See section
#'     *Deconvolution*.
#' @param variablePw,minRatio See section *Deconvolution*.
#' @param peakMethod,peakWindow,peakThreshold,normThresh,peakNorm See
#'     section *Peaks*.
#' @param integrationRange,halfWindowSize,noise,snr,k See section *Peaks*.
#'
#' @param file `character(1)`, path to a UniDec configuration file (to
#'     read, or to write with `writeUniDecConfig()`; an existing file is
#'     replaced).
#'
#' @param ... for `readUniDecConfig()`: settings of `UniDecParam()` that
#'     replace the values in the file, for example
#'     `peakThreshold = 0.05`.
#'
#' @param object a `UniDecParam`. For `writeUniDecConfig()`, the
#'     settings to write.
#'
#' @return `UniDecParam()` and `readUniDecConfig()` return a
#'     `UniDecParam` object. `writeUniDecConfig()` returns `file`,
#'     invisibly.
#'
#' @references
#' Marty MT, Baldwin AJ, Marklund EG, Hochberg GKA, Benesch JLP,
#' Robinson CV (2015). Bayesian deconvolution of mass and ion mobility
#' spectra: from binary interactions to polydisperse ensembles.
#' *Analytical Chemistry*, 87(8), 4370-4376.
#' \doi{10.1021/acs.analchem.5b00140}
#'
#' @name UniDecParam
#'
#' @examples
#' ## UniDec's default settings
#' p <- UniDecParam()
#' p
#'
#' ## A native MS run of a 800 kDa complex
#' p <- UniDecParam(chargeRange = c(50, 80), massRange = c(1e5, 1e6),
#'     massBinSize = 100, peakWidth = 5, backgroundWidth = 100)
#'
#' ## Settings from a UniDec configuration file
#' f <- tempfile(fileext = ".dat")
#' writeLines(c("startz 5", "endz 29", "massbins 10.0", "mzsig 6.0"), f)
#' readUniDecConfig(f)
#'
#' ## The same, with a lower peak threshold
#' readUniDecConfig(f, peakThreshold = 0.05)
#'
#' ## Settings chosen in R, written for UniDec and read back
#' p <- UniDecParam(chargeRange = c(50, 80), peakWidth = 5)
#' f2 <- tempfile(fileext = "_conf.dat")
#' writeUniDecConfig(p, f2)
#' head(readLines(f2))
#' readUniDecConfig(f2)
NULL

#' @rdname UniDecParam
#'
#' @importClassesFrom ProtGenerics Param
#'
#' @importFrom methods setClass new validObject is slot prototype
#'
#' @exportClass UniDecParam
setClass("UniDecParam",
    contains = "Param",
    slots = c(
        mzRange = "numeric", smashList = "matrix",
        detectorEffVa = "numeric", smoothWidth = "numeric",
        smoothMethod = "character", mzBinSize = "numeric",
        linFlag = "integer", backgroundType = "integer",
        backgroundWidth = "numeric", backgroundMethod = "character",
        reductionPercent = "numeric", normalizeData = "logical",
        intensityThreshold = "numeric",
        chargeRange = "integer", massRange = "numeric",
        massBinSize = "numeric", peakWidth = "numeric",
        peakShape = "character", iterations = "integer",
        adductMass = "numeric", zzSig = "numeric", pSig = "numeric",
        beta = "numeric", mSig = "numeric", mOlig = "numeric",
        mtabSig = "numeric", zpsFn = "integer",
        suppressionTopN = "numeric", suppressionTopX = "numeric",
        suppressionPercent = "numeric", suppressionStartIt = "numeric",
        suppressionHarmonic = "numeric",
        suppressionSatellite = "numeric", aggressive = "integer",
        rawFlag = "integer", rescaleNewBlur = "integer",
        nativeZRange = "numeric", poolFlag = "integer",
        noiseFlag = "integer", baselineFlag = "integer",
        orbiMode = "integer", filterWidth = "numeric",
        zeroLog = "numeric", variablePw = "integer",
        minRatio = "numeric",
        peakMethod = "character", peakWindow = "numeric",
        peakThreshold = "numeric", normThresh = "numeric",
        peakNorm = "integer", integrationRange = "numeric",
        halfWindowSize = "integer",
        noise = "character", snr = "numeric", k = "integer"),
    prototype = prototype(
        mzRange = c(NA_real_, NA_real_),
        smashList = matrix(numeric(), 0L, 2L),
        detectorEffVa = 0, smoothWidth = 0, smoothMethod = "unidec",
        mzBinSize = 0, linFlag = 2L, backgroundType = 2L,
        backgroundWidth = 0, backgroundMethod = "unidec",
        reductionPercent = 0, normalizeData = TRUE,
        intensityThreshold = 0,
        chargeRange = c(1L, 50L), massRange = c(5000, 500000),
        massBinSize = 10, peakWidth = 0.85, peakShape = "gaussian",
        iterations = 100L, adductMass = 1.007276467, zzSig = 1,
        pSig = 1, beta = 0, mSig = 0, mOlig = 0, mtabSig = 0,
        zpsFn = 0L, suppressionTopN = 0, suppressionTopX = 0,
        suppressionPercent = 0, suppressionStartIt = 3,
        suppressionHarmonic = 0, suppressionSatellite = 0,
        aggressive = 0L, rawFlag = 0L, rescaleNewBlur = 1L,
        nativeZRange = c(-1000, 1000), poolFlag = 2L, noiseFlag = 0L,
        baselineFlag = 1L, orbiMode = 0L, filterWidth = 20,
        zeroLog = -12, variablePw = 0L, minRatio = 0,
        peakMethod = "unidec", peakWindow = 500, peakThreshold = 0.1,
        normThresh = 1, peakNorm = 1L,
        integrationRange = c(NA_real_, NA_real_), halfWindowSize = 2L,
        noise = "MAD", snr = 0, k = 0L))

## ---- Validity -----------------------------------------------------------

## TRUE if x is one non-missing number.
.isNumber <- function(x) is.numeric(x) && length(x) == 1L && !is.na(x)

## Check that a range is two numbers, the lower one first; `open` allows
## missing and infinite bounds.
.checkRange <- function(x, name, open = FALSE) {
    if (length(x) != 2L || (!open && anyNA(x)))
        return(paste0("'", name, "' must be two numbers (lower, upper)"))
    if (!open && any(is.infinite(x)))
        return(paste0("'", name, "' must be finite"))
    if (!anyNA(x) && x[1L] > x[2L])
        return(paste0("'", name, "' must have the lower bound first"))
    NULL
}

## Ranges and the smash windows.
.validRanges <- function(object) {
    msg <- c(
        .checkRange(object@mzRange, "mzRange", open = TRUE),
        .checkRange(object@chargeRange, "chargeRange"),
        .checkRange(object@massRange, "massRange"),
        .checkRange(object@nativeZRange, "nativeZRange"),
        .checkRange(object@integrationRange, "integrationRange",
            open = TRUE))
    if (length(object@chargeRange) == 2L && !anyNA(object@chargeRange) &&
        object@chargeRange[1L] < 1L)
        msg <- c(msg, "'chargeRange' must be 1 or higher")
    if (length(object@massRange) == 2L && !anyNA(object@massRange) &&
        object@massRange[1L] < 0)
        msg <- c(msg, "'massRange' must not be negative")
    if (!is.numeric(object@smashList) || ncol(object@smashList) != 2L ||
        anyNA(object@smashList))
        msg <- c(msg, paste0("'smashList' must be a numeric matrix with ",
            "two columns (centre, half-width)"))
    msg
}

## All other slots hold one value; method slots one of their choices.
.validSingleValues <- function(object) {
    ranges <- c("mzRange", "smashList", "chargeRange", "massRange",
        "nativeZRange", "integrationRange")
    choices <- list(smoothMethod = .SMOOTH_METHODS,
        backgroundMethod = .BACKGROUND_METHODS, peakMethod = .PEAK_METHODS,
        peakShape = .PEAK_SHAPES, noise = c("MAD", "SuperSmoother"))
    msg <- character()
    for (s in setdiff(.UNIDEC_PARAM_MAP$slot, ranges)) {
        v <- slot(object, s)
        if (length(v) != 1L || is.na(v) || is.infinite(v)) {
            msg <- c(msg, paste0("'", s, "' must be a single ",
                if (is.numeric(v)) "finite ", "value"))
            next
        }
        if (s %in% names(choices) && !v %in% choices[[s]])
            msg <- c(msg, paste0("'", s, "' must be one of ",
                paste0("\"", choices[[s]], "\"", collapse = ", ")))
    }
    msg
}

## Allowed values of single settings; assumes .validSingleValues() passed.
.validBounds <- function(object) {
    msg <- character()
    if (object@massBinSize <= 0)
        msg <- c(msg, "'massBinSize' must be positive")
    if (object@peakWidth < 0)
        msg <- c(msg, "'peakWidth' must not be negative")
    if (object@iterations < 1L)
        msg <- c(msg, "'iterations' must be 1 or more")
    if (!object@linFlag %in% 0:4)
        msg <- c(msg, "'linFlag' must be 0 to 4")
    if (!object@backgroundType %in% 0:5)
        msg <- c(msg, "'backgroundType' must be 0 to 5")
    ## UniDec's modes 2 and 3 drop the grids that the peak scores need.
    if (!object@rawFlag %in% 0:1)
        msg <- c(msg, "'rawFlag' must be 0 or 1")
    if (object@variablePw != 0L)
        msg <- c(msg, paste0("'variablePw' must be 0: variable peak ",
            "widths are not supported"))
    if (!object@poolFlag %in% 0:2)
        msg <- c(msg, "'poolFlag' must be 0 to 2")
    if (object@smoothWidth < 0 || object@mzBinSize < 0)
        msg <- c(msg, "'smoothWidth' and 'mzBinSize' must not be negative")
    if (object@linFlag == 2L && object@mzBinSize > 0 &&
        object@mzBinSize < 1)
        msg <- c(msg, paste0("'mzBinSize' must be at least 1 with ",
            "'linFlag' 2, where it is a number of data points; use ",
            "'linFlag' 0 for a bin size in m/z"))
    if (object@peakWindow <= 0)
        msg <- c(msg, "'peakWindow' must be positive")
    r <- object@integrationRange
    r[is.na(r)] <- (c(-1, 1) * object@peakWindow)[is.na(r)]
    if (any(is.infinite(r)) || r[1L] >= r[2L])
        msg <- c(msg, paste0("'integrationRange' must be finite, with the ",
            "lower bound (or minus 'peakWindow') below the upper one (or ",
            "'peakWindow')"))
    if (object@halfWindowSize < 1L || object@k < 0L || object@snr < 0)
        msg <- c(msg, paste0("'halfWindowSize' must be 1 or more, 'k' ",
            "and 'snr' must not be negative"))
    msg
}

.validUniDecParam <- function(object) {
    msg <- c(.validRanges(object), .validSingleValues(object))
    if (!length(msg))
        msg <- .validBounds(object)
    if (length(msg)) msg else TRUE
}

#' @importFrom methods setValidity
setValidity("UniDecParam", .validUniDecParam)

## ---- Constructor ----------------------------------------------------------

#' @rdname UniDecParam
#'
#' @export
UniDecParam <- function(mzRange = c(NA_real_, NA_real_),
    smashList = matrix(numeric(), 0L, 2L), detectorEffVa = 0,
    smoothWidth = 0, smoothMethod = "unidec", mzBinSize = 0, linFlag = 2L,
    backgroundType = 2L, backgroundWidth = 0, backgroundMethod = "unidec",
    reductionPercent = 0, normalizeData = TRUE, intensityThreshold = 0,
    chargeRange = c(1L, 50L), massRange = c(5000, 500000),
    massBinSize = 10, peakWidth = 0.85, peakShape = "gaussian",
    iterations = 100L, adductMass = 1.007276467, zzSig = 1, pSig = 1,
    beta = 0, mSig = 0, mOlig = 0, mtabSig = 0, zpsFn = 0L,
    suppressionTopN = 0, suppressionTopX = 0, suppressionPercent = 0,
    suppressionStartIt = 3, suppressionHarmonic = 0,
    suppressionSatellite = 0, aggressive = 0L, rawFlag = 0L,
    rescaleNewBlur = 1L, nativeZRange = c(-1000, 1000), poolFlag = 2L,
    noiseFlag = 0L, baselineFlag = 1L, orbiMode = 0L, filterWidth = 20,
    zeroLog = -12, variablePw = 0L, minRatio = 0, peakMethod = "unidec",
    peakWindow = 500, peakThreshold = 0.1, normThresh = 1, peakNorm = 1L,
    integrationRange = c(NA_real_, NA_real_), halfWindowSize = 2L,
    noise = "MAD", snr = 0, k = 0L) {
    if (is.numeric(smashList) && is.null(dim(smashList)) &&
        length(smashList) == 2L)
        smashList <- matrix(smashList, 1L)
    args <- as.list(environment())
    int <- names(Filter(function(s) s == "integer",
        methods::getSlots("UniDecParam")))
    for (s in intersect(int, names(args))) {
        v <- args[[s]]
        if (is.numeric(v) && all(is.na(v) | v == round(v)))
            args[[s]] <- as.integer(v)
    }
    args$mzRange <- as.numeric(args$mzRange)
    args$integrationRange <- as.numeric(args$integrationRange)
    if (is.numeric(args$smashList))
        storage.mode(args$smashList) <- "double"
    do.call(new, c(list("UniDecParam"), args))
}

## ---- show -----------------------------------------------------------------

## Format a slot value for show().
.formatSlot <- function(v) {
    if (is.matrix(v))
        return(if (nrow(v)) paste(nrow(v), "window(s)") else "none")
    if (is.character(v))
        return(paste0("\"", v, "\"", collapse = ", "))
    paste(format(v, digits = 10, trim = TRUE, scientific = FALSE,
        drop0trailing = TRUE), collapse = ", ")
}

#' @rdname UniDecParam
#'
#' @importFrom methods setMethod show
#'
#' @exportMethod show
setMethod("show", "UniDecParam", function(object) {
    cat("Object of class \"UniDecParam\"\n")
    def <- new("UniDecParam")
    for (g in c("preprocessing", "deconvolution", "peaks")) {
        cat(" ", toupper(substr(g, 1L, 1L)), substring(g, 2L), ":\n",
            sep = "")
        slots <- .UNIDEC_PARAM_MAP$slot[.UNIDEC_PARAM_MAP$group == g]
        changed <- vapply(slots, function(s)
            !identical(slot(object, s), slot(def, s)), logical(1L))
        ## Expert settings are shown only when they differ from the
        ## default, so the summary stays short.
        everyday <- c("mzRange", "smoothWidth", "mzBinSize",
            "backgroundWidth", "normalizeData", "chargeRange", "massRange",
            "massBinSize", "peakWidth", "peakShape", "iterations",
            "peakMethod", "peakWindow", "peakThreshold")
        for (s in slots[slots %in% everyday | changed])
            cat("  ", s, ": ", .formatSlot(slot(object, s)), "\n",
                sep = "")
    }
    cat(" Other settings at UniDec's defaults are not shown.\n")
    invisible(NULL)
})

## ---- Conversion to and from UniDec keywords ---------------------------

## Internal. UniDecParam -> named list of UniDec configuration keywords,
## the form taken by .preprocessUniDec(), .runUniDecCore() and
## .unidecPeaks(). All keywords are written, as Python UniDec does, so
## the C core never falls back on its own (different) defaults.
.paramToConfig <- function(param) {
    cfg <- list(imflag = 0, cdmsflag = 0, isotopemode = 0, isomode = 0,
        doubledec = 0)
    for (i in seq_len(nrow(.UNIDEC_PARAM_MAP))) {
        s <- .UNIDEC_PARAM_MAP$slot[i]
        kw <- strsplit(.UNIDEC_PARAM_MAP$keyword[i], " ")[[1L]]
        if (!length(kw))
            next
        v <- slot(param, s)
        if (s == "peakShape")
            v <- match(v, .PEAK_SHAPES) - 1L
        if (s == "smashList") {
            cfg$smashflag <- as.numeric(nrow(v) > 0L)
            cfg$smashlist <- if (nrow(v)) v else NULL
            next
        }
        if (is.logical(v))
            v <- as.numeric(v)
        if (length(kw) == 2L) {
            cfg[[kw[1L]]] <- as.numeric(v[1L])
            cfg[[kw[2L]]] <- as.numeric(v[2L])
        } else cfg[[kw]] <- as.numeric(v)
    }
    ## Unset m/z bounds stay NA, which the preprocessing reads as "up to
    ## the end of the data" (UniDec writes empty strings); so do unset
    ## integration bounds, which .measurePeaks() replaces.
    cfg$numz <- cfg$endz - cfg$startz + 1
    cfg
}

## Internal. Named list of UniDec keywords (as .readUniDecConfig() reads
## them) -> UniDecParam. Keywords not given keep the defaults.
.configToParam <- function(config, overrides = list()) {
    unsupported <- c(imflag = "ion mobility", cdmsflag = "charge detection",
        isotopemode = "isotope mode", isomode = "isotope mode",
        doubledec = "double deconvolution")
    for (k in intersect(names(unsupported), names(config))) {
        v <- config[[k]]
        on <- if (is.character(v)) tolower(v) %in% c("true", "1") else
            isTRUE(v != 0)
        if (on)
            stop(unsupported[[k]], " (", k, ") is not supported by ",
                "unidecr's 1D workflow")
    }
    ## UniDec writes these keywords only if it uses the files.
    files <- c(mfile = "a list of masses",
        manualfile = "manual charge assignments")
    used <- files[names(files) %in% names(config)]
    if (length(used))
        warning("the configuration uses ", paste0(used, " (", names(used),
            ")", collapse = " and "), ", which unidecr does not support; ",
            "the deconvolution runs without, so its result can differ ",
            "from UniDec's", call. = FALSE)
    num <- function(v) {
        if (is.null(v) || (is.character(v) && !nzchar(v)))
            return(NA_real_)
        .asNumber(v)
    }
    ## Older configuration files name the charge peak shape "zpsfn".
    if (!is.null(config$zpsfn) && is.null(config$psfunz))
        config$psfunz <- config$zpsfn
    def <- new("UniDecParam")
    args <- list()
    for (i in seq_len(nrow(.UNIDEC_PARAM_MAP))) {
        s <- .UNIDEC_PARAM_MAP$slot[i]
        kw <- strsplit(.UNIDEC_PARAM_MAP$keyword[i], " ")[[1L]]
        if (!length(kw) || !any(kw %in% names(config)))
            next
        if (s == "smashList") {
            args$smashList <- config$smashlist
            next
        }
        ## A range with one bound given keeps the default for the other.
        v <- if (length(kw) == 2L) as.numeric(slot(def, s)) else NA_real_
        given <- kw %in% names(config)
        v[given] <- vapply(config[kw[given]], num, numeric(1L),
            USE.NAMES = FALSE)
        if (s == "peakShape")
            v <- .PEAK_SHAPES[v + 1L]
        if (s == "normalizeData")
            v <- v != 0
        ## Fast Profile (2) and Fast Centroid (3) are 0 and 1 without the
        ## charge state grids, which keepGrids decides here.
        if (s == "rawFlag" && v %in% 2:3)
            v <- v - 2
        args[[s]] <- v
    }
    args[names(overrides)] <- overrides
    if (isTRUE(num(config$smashflag) == 1) && is.null(args$smashList))
        warning("the configuration switches on smash windows, but their ",
            "list is not stored in UniDec's configuration file; set ",
            "'smashList' to use them")
    do.call(UniDecParam, args)
}

#' @rdname UniDecParam
#'
#' @export
readUniDecConfig <- function(file, ...) {
    if (!is.character(file) || length(file) != 1L || !file.exists(file))
        stop("'file' must be the path to an existing file")
    .configToParam(.readUniDecConfig(file), .namedSettings(...))
}

## Settings given in `...` as a list; every one needs a name.
.namedSettings <- function(...) {
    x <- list(...)
    if (length(x) && (is.null(names(x)) || any(!nzchar(names(x)))))
        stop("settings in '...' must be named", call. = FALSE)
    x
}

#' @rdname UniDecParam
#'
#' @export
writeUniDecConfig <- function(object, file) {
    if (!is(object, "UniDecParam"))
        stop("'object' must be a UniDecParam")
    if (!is.character(file) || length(file) != 1L || is.na(file) ||
        !nzchar(file))
        stop("'file' must be a single file path")
    validObject(object)
    other <- c(smoothMethod = object@smoothMethod,
        backgroundMethod = object@backgroundMethod,
        peakMethod = object@peakMethod)
    other <- other[other != "unidec"]
    if (length(other))
        warning("UniDec has only its own methods; not written: ",
            paste0(names(other), " = \"", other, "\"", collapse = ", "))
    if (nrow(object@smashList))
        warning("'smashList' is not written: UniDec does not keep smash ",
            "windows in its configuration file")
    cfg <- .paramToConfig(object)
    cfg$smashlist <- NULL
    ## Unset values (m/z and integration bounds) are written empty, which
    ## UniDec reads as not set.
    cfg[vapply(cfg, is.na, logical(1))] <- ""
    .writeUniDecConfig(cfg, file)
}
