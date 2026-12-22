// OpenMP thread count of the UniDec core (src/unidec/).
//
// The core's loops use OpenMP when the package is built with it
// (SHLIB_OPENMP_CFLAGS in src/Makevars*). Without a set thread count,
// OpenMP would use every logical core in every R process, including
// each BiocParallel worker, so .runUniDecCore() (R/unidec_core.R) sets
// it before every call of the core and restores it afterwards.

#include <Rcpp.h>
#ifdef _OPENMP
#include <omp.h>
#endif

// Set the number of OpenMP threads for the following parallel regions
// of the calling R process and return the previous setting. Without
// OpenMP this does nothing and returns 1.
// [[Rcpp::export(.ompSetThreads)]]
int ompSetThreads(int n) {
    if (n < 1)
        Rcpp::stop("'n' must be a positive integer");
#ifdef _OPENMP
    const int old = omp_get_max_threads();
    omp_set_num_threads(n);
    return old;
#else
    return 1;
#endif
}

// End the OpenMP threads that this process keeps for its next parallel
// region. GNU's OpenMP library does not support fork() while they exist:
// a forked BiocParallel worker (MulticoreParam) that starts threads of
// its own would wait for ever for the parent's. New threads start by
// themselves when needed. omp_pause_resource_all() is in GCC from
// version 9 (which reports an older _OPENMP) and in OpenMP 5.0.
// [[Rcpp::export(.ompReleaseThreads)]]
void ompReleaseThreads() {
#if defined(_OPENMP) && (_OPENMP >= 201811 || \
    (defined(__GNUC__) && !defined(__clang__) && __GNUC__ >= 9))
    omp_pause_resource_all(omp_pause_hard);
#endif
}

// TRUE if the core was built with OpenMP.
// [[Rcpp::export(.ompAvailable)]]
bool ompAvailable() {
#ifdef _OPENMP
    return true;
#else
    return false;
#endif
}
