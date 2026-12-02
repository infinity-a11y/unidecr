// Placeholder used only to prove that the compiled-code toolchain builds
// on all platforms. It will be removed once the UniDec wrapper exists.

#include <Rcpp.h>

//' Version string of the compiled unidecr library
//'
//' Returns a fixed version string from compiled C++ code. This function
//' exists only to verify that the package's compiled code builds and
//' loads correctly.
//'
//' @return A character vector of length one.
//'
//' @examples
//' unidecrVersion()
//'
//' @export
// [[Rcpp::export]]
std::string unidecrVersion() {
    return "unidecr stub 0.99.0";
}
