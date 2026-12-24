// Runs when R loads the package; Rcpp::compileAttributes() adds the call
// to R_init_unidecr() in RcppExports.cpp, after the registration of the
// compiled functions.

#include <Rcpp.h>
#include <R_ext/Rdynload.h>

// Let .Call() accept only the registered symbols, not function names
// given as text. Rcpp itself switches off only the lookup of functions
// that are not registered.
// [[Rcpp::init]]
void forceSymbols(DllInfo *dll) {
    R_forceSymbols(dll, TRUE);
}
