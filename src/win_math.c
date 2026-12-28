/* Faster exp() and log() on 64-bit Intel/AMD Windows; empty elsewhere.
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
 *
 * On ARM, and from mingw-w64 12 on, exp() and log() come from
 * ucrtbase.dll anyway, and defining them here as well is a linker error.
 * This file can go once Rtools moves to mingw-w64 12 or later.
 */

#include <stddef.h> /* defines the version of mingw-w64 */

typedef double (*mathFunction)(double);

#if defined(__x86_64__) && defined(__MINGW64_VERSION_MAJOR)
#if __MINGW64_VERSION_MAJOR < 12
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
#endif
