/* Faster exp() and log() on Windows; empty on other platforms.
 *
 * The UniDec core calls exp() and log() up to a hundred million times
 * per spectrum. With Rtools45, these calls go to mingw-w64's own
 * versions (x87 instructions), which are linked into the package and
 * take several times longer than those in ucrtbase.dll, the C runtime of
 * Windows that R is built on.
 *
 * The two functions below pass the calls on to ucrtbase.dll. The linker
 * prefers them to those of the static mingw-w64 library, so the files in
 * unidec/ stay unchanged. Other packages and R itself are not affected.
 * This file can go once Rtools moves to mingw-w64 12 or later, which
 * uses ucrtbase.dll by itself.
 */

typedef double (*mathFunction)(double);

#ifdef _WIN32
/* Pointers to the functions in the DLL, from the UCRT import library. */
extern mathFunction __imp_exp;
extern mathFunction __imp_log;

double exp(double x)
{
    return __imp_exp(x);
}

double log(double x)
{
    return __imp_log(x);
}
#endif
