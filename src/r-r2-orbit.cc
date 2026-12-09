// R entries of the orbit sampler of the full-model R-squared
// (samplers/BTR2Orbit.h): its record and a test entry to its kernel.

#include "samplers/BTR2OrbitKernel.h"
#include "samplers/BTR2OrbitReport.h"

#include <cmath>

#include <Rinternals.h>
#include <R_ext/Random.h>
#include <Rmath.h>

// A new compile generation (an integer).
extern "C" SEXP BayesTools_r2_orbit_reset(void)
{
  return Rf_ScalarInteger(jags::BayesTools::r2_orbit_reset());
}

// The decisions and counters of the compile generation 'generation' as a
// list of columns, or NULL without any decision; 'clear' sets the counters
// to zero.
extern "C" SEXP BayesTools_r2_orbit_report(SEXP generation, SEXP clear)
{
  const jags::BayesTools::R2OrbitReport report =
    jags::BayesTools::r2_orbit_report(Rf_asInteger(generation), Rf_asLogical(clear) == TRUE);
  const R_xlen_t n = static_cast<R_xlen_t>(report.id.size());
  if (n == 0) return R_NilValue;
  const int n_counts = static_cast<int>(report.count_names.size());
  const int columns = 6 + n_counts;
  SEXP out = PROTECT(Rf_allocVector(VECSXP, columns));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, columns));
  const char *const fixed[] = {"id", "status", "reason", "embedded", "units", "claimed"};
  for (int k = 0; k < 6; ++k) SET_STRING_ELT(names, k, Rf_mkChar(fixed[k]));
  SEXP id = Rf_allocVector(INTSXP, n);
  SET_VECTOR_ELT(out, 0, id);
  SEXP status = Rf_allocVector(STRSXP, n);
  SET_VECTOR_ELT(out, 1, status);
  SEXP reason = Rf_allocVector(STRSXP, n);
  SET_VECTOR_ELT(out, 2, reason);
  SEXP embedded = Rf_allocVector(STRSXP, n);
  SET_VECTOR_ELT(out, 3, embedded);
  SEXP units = Rf_allocVector(INTSXP, n);
  SET_VECTOR_ELT(out, 4, units);
  SEXP claimed = Rf_allocVector(INTSXP, n);
  SET_VECTOR_ELT(out, 5, claimed);
  for (R_xlen_t i = 0; i < n; ++i) {
    INTEGER(id)[i] = report.id[i];
    SET_STRING_ELT(status, i, Rf_mkChar(report.status[i].c_str()));
    SET_STRING_ELT(reason, i, report.reason[i].empty() ? NA_STRING : Rf_mkChar(report.reason[i].c_str()));
    SET_STRING_ELT(embedded, i, report.embedded[i].empty() ? NA_STRING : Rf_mkChar(report.embedded[i].c_str()));
    INTEGER(units)[i] = report.units[i];
    INTEGER(claimed)[i] = report.claimed[i];
  }
  for (int k = 0; k < n_counts; ++k) {
    SEXP column = Rf_allocVector(REALSXP, n);
    SET_VECTOR_ELT(out, 6 + k, column);
    for (R_xlen_t i = 0; i < n; ++i) REAL(column)[i] = report.counts[i][k];
    SET_STRING_ELT(names, 6 + k, Rf_mkChar(report.count_names[k].c_str()));
  }
  Rf_setAttrib(out, R_NamesSymbol, names);
  UNPROTECT(2);
  return out;
}

// Test entry: 'n' successive draws of logit(S) by the sampler's kernel from
// the conditional p(S | W_o) of 'parameters' = c(a, b, A_o, A_c, W_o),
// started at logit(S) = 'start', with 'steps' slice steps per draw ('slice'
// TRUE takes slice steps also when a = A), from R's generator. The slice
// width is attached as attribute "width".
extern "C" SEXP BayesTools_r2_orbit_kernel(SEXP parameters, SEXP start, SEXP n, SEXP steps, SEXP slice)
{
  if (TYPEOF(parameters) != REALSXP || Rf_length(parameters) != 5) {
    Rf_error("'parameters' must be a double vector c(a, b, A_o, A_c, W_o).");
  }
  double const *p = REAL(parameters);
  for (int k = 0; k < 5; ++k) {
    if (!(p[k] > 0.0 && std::isfinite(p[k]))) Rf_error("'parameters' must be positive and finite.");
  }
  const double theta0 = Rf_asReal(start);
  const int draws = Rf_asInteger(n);
  const int slice_steps = Rf_asInteger(steps);
  const int force = Rf_asLogical(slice);
  if (!std::isfinite(theta0) || draws == NA_INTEGER || draws < 1 || slice_steps == NA_INTEGER ||
      slice_steps < 1 || force == NA_LOGICAL) {
    Rf_error("Invalid 'start', 'n', 'steps' or 'slice'.");
  }
  const BayesTools::r2_orbit::Conditional conditional = {p[0], p[1], p[2], p[3], std::log(p[4])};
  SEXP out = PROTECT(Rf_allocVector(REALSXP, draws));
  GetRNGstate();
  auto uniform = []() { return unif_rand(); };
  auto exponential = []() { return exp_rand(); };
  auto gamma = [](double shape) { return Rf_rgamma(shape, 1.0); };
  double theta = theta0;
  unsigned long evaluations = 0, exhausted = 0;
  for (int i = 0; i < draws; ++i) {
    double log_s, log_1ms;
    BayesTools::r2_orbit::draw_share(conditional, theta, slice_steps, force == TRUE, gamma, uniform, exponential,
                                     &log_s, &log_1ms, &evaluations, &exhausted);
    theta = log_s - log_1ms;
    REAL(out)[i] = theta;
  }
  PutRNGstate();
  SEXP width = PROTECT(Rf_ScalarReal(BayesTools::r2_orbit::slice_width(conditional)));
  Rf_setAttrib(out, Rf_install("width"), width);
  SEXP stalled = PROTECT(Rf_ScalarReal(static_cast<double>(exhausted)));
  Rf_setAttrib(out, Rf_install("exhausted"), stalled);
  UNPROTECT(3);
  return out;
}
