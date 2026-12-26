// Access from R to the likelihoods of row_families.h
#define R_NO_REMAP
#include "r_native_rng.h"
#include "row_updates.h"

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Random.h>

#include <cstdio>

namespace {

template<class Body>
void guarded(Body&& body) {
  char message[512];
  try {
    body();
    return;
  } catch (const std::exception& e) {
    std::snprintf(message, sizeof(message), "%s", e.what());
  }
  Rf_error("%s", message);
}

}  // namespace

// The constant of every row
extern "C" SEXP bt_row_constants(SEXP law, SEXP y, SEXP size) {
  const int n = Rf_length(y);
  if (TYPEOF(y) != REALSXP || TYPEOF(size) != REALSXP || Rf_length(size) != n) Rf_error("Invalid data of a likelihood.");
  SEXP out = PROTECT(Rf_allocVector(REALSXP, n));
  guarded([&] {
    for (int i = 0; i < n; ++i) REAL(out)[i] = bt::rows::constant(static_cast<bt::rows::Law>(Rf_asInteger(law)), REAL(y)[i], REAL(size)[i]);
  });
  UNPROTECT(1);
  return out;
}

// Log density of every row (rows) and draw (columns). 'linear' stacks the
// linear predictors of a draw, and 'scalar' has its other parameters.
extern "C" SEXP bt_row_values(SEXP data_, SEXP linear, SEXP scalar) {
  if (TYPEOF(data_) != REALSXP || TYPEOF(linear) != REALSXP || TYPEOF(scalar) != REALSXP || !Rf_isMatrix(linear) || !Rf_isMatrix(scalar) ||
      Rf_ncols(linear) != Rf_ncols(scalar)) Rf_error("Invalid parameters of a likelihood.");
  const std::size_t draws = Rf_ncols(linear), length = Rf_nrows(linear), scalars = Rf_nrows(scalar);
  std::size_t n = 0;
  guarded([&] { n = bt::rows::Data(REAL(data_), Rf_xlength(data_)).n; });
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(n), static_cast<int>(draws)));
  guarded([&] {
    const bt::rows::Data data(REAL(data_), Rf_xlength(data_));
    bt::rows::Vec eta;
    for (std::size_t s = 0; s < draws; ++s) {
      data.gather(REAL(linear) + s*length, length, REAL(scalar) + s*scalars, scalars, eta);
      for (std::size_t i = 0; i < n; ++i) REAL(out)[i + n*s] = bt::rows::log_density(data, i, eta.data() + i*data.m) + data.constant[i];
    }
  });
  UNPROTECT(1);
  return out;
}

// Draws of the Gaussian form of every row in the predictor of one parameter,
// the weights and then the linear terms, for tests
extern "C" SEXP bt_row_draws(SEXP data_, SEXP linear, SEXP scalar, SEXP parameter, SEXP count) {
  const std::size_t draws = Rf_asInteger(count), j = Rf_asInteger(parameter) - 1;
  std::size_t n = 0;
  guarded([&] { n = bt::rows::Data(REAL(data_), Rf_xlength(data_)).n; });
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(2*n), static_cast<int>(draws)));
  GetRNGstate();
  guarded([&] {
    const bt::rows::Data data(REAL(data_), Rf_xlength(data_));
    bt::rows::Vec eta, x(n), k, w;
    data.gather(REAL(linear), Rf_xlength(linear), REAL(scalar), Rf_xlength(scalar), eta);
    if (j >= data.m) throw std::domain_error("Unknown parameter.");
    for (std::size_t i = 0; i < n; ++i) x[i] = eta[i*data.m + j];
    const bt::rows::Conditional target(data, j, eta);
    if (!target.gaussian()) throw std::domain_error("These rows have no Gaussian form.");
    bt::r::RNative rng;
    for (std::size_t s = 0; s < draws; ++s) {
      target.gaussian_rows(x, k, w, rng);
      std::copy(w.begin(), w.end(), REAL(out) + 2*n*s);
      std::copy(k.begin(), k.end(), REAL(out) + 2*n*s + n);
    }
  });
  PutRNGstate();
  UNPROTECT(1);
  return out;
}
