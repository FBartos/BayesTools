#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern SEXP BayesTools_lkj_cholesky_from_u(SEXP u, SEXP K);
extern SEXP BayesTools_lkj_cholesky_from_u_ordered(SEXP u, SEXP K, SEXP position);
extern SEXP BayesTools_lkj_log_prior_u(SEXP u, SEXP alpha);
extern SEXP BayesTools_moment_d(SEXP x, SEXP location, SEXP tau, SEXP order, SEXP log);
extern SEXP BayesTools_moment_p(SEXP q, SEXP location, SEXP tau, SEXP order, SEXP lower_tail, SEXP log_p);
extern SEXP BayesTools_moment_q(SEXP p, SEXP location, SEXP tau, SEXP order, SEXP lower_tail, SEXP log_p);
extern SEXP BayesTools_moment_r(SEXP n, SEXP location, SEXP tau, SEXP order);
extern SEXP BayesTools_invmoment_d(SEXP x, SEXP location, SEXP tau, SEXP order, SEXP df, SEXP log);
extern SEXP BayesTools_invmoment_p(SEXP q, SEXP location, SEXP tau, SEXP order, SEXP df, SEXP lower_tail, SEXP log_p);
extern SEXP BayesTools_invmoment_q(SEXP p, SEXP location, SEXP tau, SEXP order, SEXP df, SEXP lower_tail, SEXP log_p);
extern SEXP BayesTools_invmoment_r(SEXP n, SEXP location, SEXP tau, SEXP order, SEXP df);
extern SEXP BayesTools_nonlocal_log_interval_mass(SEXP lower, SEXP upper, SEXP location, SEXP tau, SEXP order, SEXP df, SEXP inverse);
extern SEXP BayesTools_nonlocal_truncated_quantile(SEXP p, SEXP lower, SEXP upper, SEXP location, SEXP tau, SEXP order, SEXP df, SEXP inverse);
extern SEXP BayesTools_invgamma_d(SEXP x, SEXP shape, SEXP scale, SEXP log);
extern SEXP BayesTools_invgamma_p(SEXP q, SEXP shape, SEXP scale, SEXP lower_tail, SEXP log_p);
extern SEXP BayesTools_invgamma_q(SEXP p, SEXP shape, SEXP scale, SEXP lower_tail, SEXP log_p);
extern SEXP BayesTools_invgamma_r(SEXP n, SEXP shape, SEXP scale);
extern SEXP BayesTools_structured_cholesky(SEXP rho, SEXP coordinates, SEXP equicorrelation);
extern SEXP BayesTools_draw_fingerprint(SEXP x);
extern SEXP BayesTools_native_range_environment(void);
extern SEXP BayesTools_decimal_read(SEXP text);
extern SEXP BayesTools_prepare_finite_readout(void);
extern SEXP BayesTools_prepare_improper_check(void);
extern SEXP BayesTools_jags_threads(SEXP libraries, SEXP threads);
extern SEXP BayesTools_r2_orbit_reset(void);
extern SEXP BayesTools_r2_orbit_report(SEXP generation, SEXP clear);
extern SEXP BayesTools_r2_orbit_kernel(SEXP parameters, SEXP start, SEXP n, SEXP steps, SEXP slice);

static const R_CallMethodDef callMethods[] = {
  {"BayesTools_lkj_cholesky_from_u", (DL_FUNC) &BayesTools_lkj_cholesky_from_u, 2},
  {"BayesTools_lkj_cholesky_from_u_ordered", (DL_FUNC) &BayesTools_lkj_cholesky_from_u_ordered, 3},
  {"BayesTools_lkj_log_prior_u",     (DL_FUNC) &BayesTools_lkj_log_prior_u,     2},
  {"BayesTools_moment_d",            (DL_FUNC) &BayesTools_moment_d,            5},
  {"BayesTools_moment_p",            (DL_FUNC) &BayesTools_moment_p,            6},
  {"BayesTools_moment_q",            (DL_FUNC) &BayesTools_moment_q,            6},
  {"BayesTools_moment_r",            (DL_FUNC) &BayesTools_moment_r,            4},
  {"BayesTools_invmoment_d",         (DL_FUNC) &BayesTools_invmoment_d,         6},
  {"BayesTools_invmoment_p",         (DL_FUNC) &BayesTools_invmoment_p,         7},
  {"BayesTools_invmoment_q",         (DL_FUNC) &BayesTools_invmoment_q,         7},
  {"BayesTools_invmoment_r",         (DL_FUNC) &BayesTools_invmoment_r,         5},
  {"BayesTools_nonlocal_log_interval_mass", (DL_FUNC) &BayesTools_nonlocal_log_interval_mass, 7},
  {"BayesTools_nonlocal_truncated_quantile", (DL_FUNC) &BayesTools_nonlocal_truncated_quantile, 8},
  {"BayesTools_invgamma_d",          (DL_FUNC) &BayesTools_invgamma_d,          4},
  {"BayesTools_invgamma_p",          (DL_FUNC) &BayesTools_invgamma_p,          5},
  {"BayesTools_invgamma_q",          (DL_FUNC) &BayesTools_invgamma_q,          5},
  {"BayesTools_invgamma_r",          (DL_FUNC) &BayesTools_invgamma_r,          3},
  {"BayesTools_structured_cholesky", (DL_FUNC) &BayesTools_structured_cholesky, 3},
  {"BayesTools_draw_fingerprint",    (DL_FUNC) &BayesTools_draw_fingerprint,    1},
  {"BayesTools_native_range_environment", (DL_FUNC) &BayesTools_native_range_environment, 0},
  {"BayesTools_decimal_read",        (DL_FUNC) &BayesTools_decimal_read,        1},
  {"BayesTools_prepare_finite_readout", (DL_FUNC) &BayesTools_prepare_finite_readout, 0},
  {"BayesTools_prepare_improper_check", (DL_FUNC) &BayesTools_prepare_improper_check, 0},
  {"BayesTools_jags_threads",        (DL_FUNC) &BayesTools_jags_threads,        2},
  {"BayesTools_r2_orbit_reset",      (DL_FUNC) &BayesTools_r2_orbit_reset,      0},
  {"BayesTools_r2_orbit_report",     (DL_FUNC) &BayesTools_r2_orbit_report,     2},
  {"BayesTools_r2_orbit_kernel",     (DL_FUNC) &BayesTools_r2_orbit_kernel,     5},
  {NULL, NULL, 0}
};

void R_init_BayesTools(DllInfo *dll)
{
  R_registerRoutines(dll, NULL, callMethods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
