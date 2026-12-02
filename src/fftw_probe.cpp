// Minimal probe that links the single-precision FFTW library
// (libfftw3f). It verifies that the build system finds FFTW on every
// platform before the UniDec sources, which depend on it, are added.

#include <Rcpp.h>
#include <fftw3.h>

//' Version string of the linked FFTW library
//'
//' Returns the version string of the single-precision FFTW library
//' (`libfftw3f`) that unidecr was built against, as reported by FFTW's
//' `fftwf_version`. It exists to verify that FFTW was found and linked
//' correctly.
//'
//' @return A character vector of length one, e.g.
//'     `"fftw-3.3.10-sse2-avx"`.
//'
//' @examples
//' fftwVersion()
//'
//' @export
// [[Rcpp::export]]
std::string fftwVersion() {
    return std::string(fftwf_version);
}
