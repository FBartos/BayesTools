/* Faster log() and exp() for package libraries on 64-bit Windows.
 *
 * MinGW links its own log() and exp() into every library. They run on the x87
 * unit and take 27 and 12 ns, against 3 ns in the Windows runtime that R loads
 * anyway. Include this header in exactly one C file of a package: the two
 * definitions then replace the MinGW functions within that library only. Both
 * versions are accurate to about one unit in the last place.
 */
#ifndef BAYESTOOLS_WINDOWS_MATH_H
#define BAYESTOOLS_WINDOWS_MATH_H

#if defined(_WIN32) && defined(__MINGW64__) && defined(__x86_64__)
#include <crtdefs.h>
#endif

/* Set by crtdefs.h if the library uses ucrtbase.dll, as all of R >= 4.2 does */
#if defined(_UCRT) && defined(__MINGW64__) && defined(__x86_64__)

#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>

typedef double (*bt_math_function)(double);

/* Resolved at the first call, which may precede the library's constructors.
 * Concurrent first calls store the same address. */
#define BT_WINDOWS_MATH(name)                                                  \
  double name(double x) {                                                      \
    static bt_math_function runtime = NULL;                                    \
    bt_math_function f = __atomic_load_n(&runtime, __ATOMIC_RELAXED);          \
    if (!f) {                                                                  \
      f = (bt_math_function)(void (*)(void))                                   \
        GetProcAddress(GetModuleHandleA("ucrtbase.dll"), #name);               \
      __atomic_store_n(&runtime, f, __ATOMIC_RELAXED);                         \
    }                                                                          \
    return f(x);                                                               \
  }

BT_WINDOWS_MATH(log)
BT_WINDOWS_MATH(exp)

#undef BT_WINDOWS_MATH

#endif

#endif
