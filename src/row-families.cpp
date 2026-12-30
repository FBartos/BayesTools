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
// Data terms in bt::rows::log_density() for bt_rows().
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
// Native evaluation of bt_row_loglik() by bt::rows::log_density().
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
// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Conditional Gaussian coefficients on the response scale
//'
//' Tests use the same conditional coefficients as the distributional sampler.
//'
//' @section Model and estimand of Gaussian and Student location updates:
//' Given the other parameters of `bt_rows()`, a Gaussian response has
//' variance \eqn{\sigma_i^2/d_i} for weight \eqn{d_i}. A Student response
//' has scale \eqn{\sigma_i} and degrees of freedom \eqn{\nu_i}. At the
//' current location \eqn{x_i}, obtain the coefficients of the log
//' kernel \eqn{k_i x-w_i x^2/2} in a candidate location \eqn{x}.
//'
//' @section Derivation:
//' 1. For a Gaussian row expand the squared residual to obtain
//'    \eqn{w_i=d_i/\sigma_i^2} and \eqn{k_i=w_i y_i}.
//' 2. For Student errors draw the relative precision \eqn{\lambda_i}
//'    as in `bt::reduced::RowLaw::draw()` with the row's own scale and
//'    degrees of freedom. `gaussian_rows` divides by the squared scale
//'    here, so \eqn{w_i=\lambda_i/\sigma_i^2} and \eqn{k_i=w_i y_i}.
//'
//' @section What must not change:
//' Return response-scale coefficients here. The sampler uses unit scale
//' except for the Gaussian mean with `average` \eqn{A}. Then
//' `gaussian_update()` passes \eqn{A^2 w_i,A^2 k_i} as relative coefficients
//' to `weigh()`. The Student layout retains the squared-response term
//' and \eqn{-n\log A} when evaluating the plan at scale \eqn{A}.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-rows.R`
//' * `tests/testthat/test-maths-t6.R`
//'
//' @param data_ Packed response and links.
//' @param linear,scalar Stacked predictors and encoded scalars.
//' @param parameter One-based index of the location.
//' @param count Number of draws.
//' @return One column per draw, all precisions followed by all linear terms.
//' @noRd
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
