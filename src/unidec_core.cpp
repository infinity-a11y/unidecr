// Bridge between R and the UniDec 1D deconvolution core (src/unidec/).
//
// The call path follows the prototype in UniDec's rcpp_unidec.cpp and
// udinterface.cpp: default configuration -> read parameters ->
// copy the spectrum into the core's input arrays -> run the core ->
// copy the result arrays back into R vectors -> free the C memory.
//
// Internal: R code calls this through .runUniDecCore() in
// R/unidec_core.R, which checks the arguments first.

#include <Rcpp.h>
#include <climits>
#include <cstdlib>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

// The UniDec core is C. Some of its headers (udmain.h, udstruct.h)
// declare C linkage for C++ themselves, others (UD_score.h, which
// udmain.h includes) do not, so wrap them all.
extern "C" {
#include "udstruct.h"
#include "udmain.h"
#include "udio.h"
#include "udcore.h"
#include "UD_score.h"
}

namespace {

// Own the core's input arrays and free them however this function is
// left: normally, through an R error (Rcpp::stop) or through an error
// raised inside the core (UD_EXIT -> Rf_error, caught by
// Rcpp::unwindProtect below).
struct InputGuard {
    Input inp;
    InputGuard() : inp(InitInputs()) {}
    ~InputGuard() { FreeInputs(inp); }
};

struct DeconGuard {
    Decon decon;
    DeconGuard() : decon(InitDecon()) {}
    ~DeconGuard() { FreeDecon(decon); }
};

Rcpp::NumericVector floatsToR(const float *x, int n) {
    if (x == NULL || n <= 0)
        return Rcpp::NumericVector(0);
    Rcpp::NumericVector out(n);
    for (int i = 0; i < n; i++)
        out[i] = x[i];
    return out;
}

// A grid the core keeps as a row-major float array (index2D(ncol, i, j)
// in udtools.h) as an R matrix with nrow rows and ncol columns.
Rcpp::NumericMatrix gridToR(const float *x, int nrow, int ncol) {
    if (x == NULL || nrow <= 0 || ncol <= 0)
        return Rcpp::NumericMatrix(0, 0);
    Rcpp::NumericMatrix out(nrow, ncol);
    for (int i = 0; i < nrow; i++)
        for (int j = 0; j < ncol; j++)
            out(i, j) = x[static_cast<size_t>(i) * ncol + j];
    return out;
}

float *rToFloats(const Rcpp::NumericVector &x) {
    float *out = static_cast<float *>(std::calloc(x.size(), sizeof(float)));
    if (out == NULL)
        Rcpp::stop("out of memory");
    for (R_xlen_t i = 0; i < x.size(); i++)
        out[i] = static_cast<float>(x[i]);
    return out;
}

// Largest peak shape table that the core may allocate, in values of
// 4 bytes (4.3 GB). The core counts them in an int, which wraps around
// at twice this size and then crashes R. UniDec itself warns above 4 GB
// that the data may exhaust the memory.
const double MAX_PEAK_SHAPE = 1073741824.0;

// Stop if the spectrum is too large for the core. For each data point
// SetUpPeakShape() in udcore.c stores the peak shape at every point
// within reach of the peak, so the table grows with the square of the
// point density. The same function as in the core, SetStartsEnds(),
// gives the number of points within reach.
void checkSize(const Config &config, const Input &inp) {
    const double n = config.lengthmz;
    if (n * config.numz > INT_MAX)
        Rcpp::stop("too many data points and charge states for the UniDec "
            "core; reduce the data points with 'mzBinSize' or 'mzRange'");
    if (config.mzsig == 0 || config.speedyflag != 0)
        return;
    std::vector<int> starts(config.lengthmz), ends(config.lengthmz);
    const double width = SetStartsEnds(config, &inp, starts.data(),
        ends.data());
    // Some settings need a second, reversed table of the same size.
    const int tables = (config.mzsig < 0 || config.beta < 0) ? 2 : 1;
    const double size = n * width * tables;
    if (size <= MAX_PEAK_SHAPE)
        return;
    std::ostringstream msg;
    msg << std::fixed << std::setprecision(0) << "the data points are too "
        "dense for the UniDec core: " << n << " points, up to " << width <<
        " of them within one peak, would need " << std::setprecision(1) <<
        size * sizeof(float) / 1e9 << " GB of memory (limit " <<
        MAX_PEAK_SHAPE * sizeof(float) / 1e9 << " GB); merge data points "
        "with 'mzBinSize', and check that 'peakWidth' is not too large";
    Rcpp::stop(msg.str());
}

} // namespace

// Run the UniDec deconvolution core on one spectrum.
//
// configFile: a UniDec configuration file ("keyword value" per line,
//   the format of UniDec's _conf.dat), read by UniDec's own LoadConfig()
//   on top of SetDefaultConfig().
// mz, intensity: the spectrum as the core receives it, i.e. already
//   preprocessed; sorted by m/z (checked on the R side).
// verbose: let the core print its progress to the R console.
//
// [[Rcpp::export(.udRunCore)]]
Rcpp::List udRunCore(std::string configFile, Rcpp::NumericVector mz,
    Rcpp::NumericVector intensity, bool verbose = false) {
    const R_xlen_t n = mz.size();
    if (intensity.size() != n || n < 2)
        Rcpp::stop("'mz' and 'intensity' must have the same length >= 2");
    if (n > INT_MAX)
        Rcpp::stop("spectrum too long for the UniDec core");

    Config config;
    SetDefaultConfig(&config);
    config.filetype = 0;
    config.silent = verbose ? 0 : 1;
    // LoadConfig() stops with UD_EXIT if the file cannot be read; see
    // the note on unwindProtect below.
    Rcpp::unwindProtect([&]() {
        config = LoadConfig(config, configFile.c_str());
        return R_NilValue;
    });
    config.silent = verbose ? 0 : 1;
    config.lengthmz = static_cast<int>(n);
    if (config.mflag || config.manualflag || config.variablepw ||
        config.imflag || config.cdmsflag)
        Rcpp::stop("mass lists (mfile), manual assignments, variable "
            "peak widths, ion mobility and CD-MS are not supported yet");

    InputGuard in;
    in.inp.dataMZ = rToFloats(mz);
    in.inp.dataInt = rToFloats(intensity);
    // No mass list: the core still expects a valid testmasses pointer.
    in.inp.testmasses = static_cast<float *>(std::calloc(1, sizeof(float)));
    checkSize(config, in.inp);
    DeconGuard out;

    // An error inside the core (UD_EXIT) longjmps out of C code.
    // unwindProtect turns that jump into a C++ exception, so the guards
    // above free the inputs and outputs before R reports the error.
    // Memory the core itself allocated before stopping is not freed.
    Rcpp::unwindProtect([&]() {
        SetupZtab(config, &in.inp);
        run_unidec_core(config, in.inp, &out.decon, verbose ? 1 : 0);
        // The core picks peaks and computes DScores and the UniScore
        // only when it may print (config.silent == 0, see the end of
        // SetupOutputs() in udmain.c). Score here in the quiet case,
        // under the same conditions the core uses, so the result does
        // not depend on 'verbose'.
        const int keepMassGrid = !config.meta_fast &&
            (config.rawflag == 0 || config.rawflag == 1);
        if (config.silent && keepMassGrid && out.decon.massgrid != NULL &&
            out.decon.mlen > 0)
            out.decon.uniscore = score(config, &out.decon, in.inp, 0, 1);
        return R_NilValue;
    });

    const Decon &d = out.decon;
    // The grids the core writes to _grid.bin and _massgrid.bin, which
    // Python UniDec reads for its peak scores: intensity per data point
    // (or mass) and charge state. rawflag 0 keeps the reconvolved grid
    // (newblur), rawflag 1 the raw one (blur); other modes keep none.
    const int keepGrids = !config.meta_fast &&
        (config.rawflag == 0 || config.rawflag == 1);
    const float *mzgrid = !keepGrids ? NULL :
        (config.rawflag == 0 ? d.newblur : d.blur);
    Rcpp::IntegerVector charges(config.numz);
    for (int j = 0; j < config.numz; j++)
        charges[j] = in.inp.nztab[j];
    Rcpp::DataFrame mass = Rcpp::DataFrame::create(
        Rcpp::Named("mass") = floatsToR(d.massaxis, d.mlen),
        Rcpp::Named("intensity") = floatsToR(d.massaxisval, d.mlen));
    Rcpp::DataFrame peaks = Rcpp::DataFrame::create(
        Rcpp::Named("mass") = floatsToR(d.peakx, d.plen),
        Rcpp::Named("height") = floatsToR(d.peaky, d.plen),
        Rcpp::Named("dscore") = floatsToR(d.dscores, d.plen));
    return Rcpp::List::create(
        Rcpp::Named("mass") = mass,
        Rcpp::Named("fit") = floatsToR(d.fitdat, config.lengthmz),
        Rcpp::Named("baseline") = floatsToR(d.baseline, config.lengthmz),
        Rcpp::Named("peaks") = peaks,
        Rcpp::Named("charges") = charges,
        Rcpp::Named("mzgrid") = gridToR(mzgrid, config.lengthmz,
            config.numz),
        Rcpp::Named("massgrid") = gridToR(keepGrids ? d.massgrid : NULL,
            d.mlen, config.numz),
        Rcpp::Named("rsquared") = static_cast<double>(d.rsquared),
        Rcpp::Named("uniscore") = static_cast<double>(d.uniscore),
        Rcpp::Named("error") = static_cast<double>(d.error),
        Rcpp::Named("iterations") = d.iterations);
}
