#ifndef BAYESTOOLS_R_NATIVE_RNG_H
#define BAYESTOOLS_R_NATIVE_RNG_H

#include <R.h>
#include <Rinternals.h>

#include <cstring>

// R's random numbers and lists for the standalone chains.
namespace bt {
namespace r {

struct RNative {
  double uniform() { return unif_rand(); }
  double normal() { return norm_rand(); }
  double exponential() { return exp_rand(); }
};

inline SEXP field(SEXP list, const char* name) {
  SEXP names = Rf_getAttrib(list, R_NamesSymbol);
  for (int i = 0; i < Rf_length(list); ++i) {
    if (std::strcmp(CHAR(STRING_ELT(names, i)), name) == 0) return VECTOR_ELT(list, i);
  }
  return R_NilValue;
}

} // namespace r
} // namespace bt
#endif
