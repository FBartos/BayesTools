// Test entry point for the updates in budget_sweep.h.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

#include <cstring>

#include "budget_sweep.h"
#include "r_native_rng.h"

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Standalone Gaussian budget chain
//'
//' Exposes one sweep for comparison with independent integrals.
//'
//' @section Model and estimand of the budget chain:
//' For the prior in `log_parts()`, hold the random gates (`open`) fixed
//' and give fixed gates independent prior log odds `odds`. In residual
//' units the coefficient vector \eqn{e} follows the exact direction law of
//' `bt_r2_coefficients()`, with zero blocks for closed fixed gates.
//' Preserve the posterior proportional to the prior times
//' \deqn{\exp(g^\top e-e^\top P e/2).}
//'
//' @section Derivation:
//' 1. Read \eqn{a,b} and the redistribution flag from `prior_`. Sum the
//'    unit concentrations for \eqn{A}. Apply `update_fixed()` to each
//'    fixed term given all the others.
//' 2. No random variance enters this test likelihood. Draw a closed random
//'    part by the independence step of `Envelope::build()` or update an open
//'    one by `budget::slice()` in log length. Then use `refresh_closed()`.
//'    Each step preserves its conditional, hence the sweep preserves the joint.
//' 3. Each column records the fixed gates, `f`, `h`, `e` and the cumulative
//'    accepted fraction of fixed length refreshes (`counts`).
//'
//' @section What must not change:
//' Keep the latent amounts of closed parts. The fraction excludes gate
//' selection and is undefined without fixed proposals.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-gaussian-sampler.R`
//' * `tests/testthat/test-maths-budget-gates.R`
//' @noRd
extern "C" SEXP bt_budget_chain(SEXP units, SEXP prior_, SEXP P, SEXP g, SEXP odds, SEXP n_) {
  using namespace bt::budget;
  using bt::r::field;
  const int n = Rf_asInteger(n_), k = Rf_length(units), p = Rf_length(g);
  if (n < 1 || k < 1 || TYPEOF(P) != REALSXP || Rf_length(P) != p*p || Rf_length(odds) != k || Rf_length(prior_) != 3) {
    Rf_error("Invalid budget chain.");
  }
  const int width = 3*k + p + 1;
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, width, n));
  char message[512] = "";
  GetRNGstate();
  try {
    Prior prior;
    prior.a = REAL(prior_)[0];
    prior.b = REAL(prior_)[1];
    prior.redistribute = REAL(prior_)[2] != 0.;
    State s;
    for (int j = 0; j < k; ++j) {
      SEXP u = VECTOR_ELT(units, j);
      Unit unit;
      unit.alpha = Rf_asReal(field(u, "alpha"));
      unit.fixed = Rf_asLogical(field(u, "fixed")) == TRUE;
      unit.random = Rf_asLogical(field(u, "random")) == TRUE;
      unit.c = Rf_asReal(field(u, "c"));
      unit.d = Rf_asReal(field(u, "d"));
      SEXP columns = field(u, "columns"), map = field(u, "map");
      for (int i = 0; i < Rf_length(columns); ++i) unit.columns.push_back(INTEGER(columns)[i] - 1);
      unit.map.assign(REAL(map), REAL(map) + Rf_length(map));
      prior.total_shape += unit.alpha;
      s.f.push_back(unit.fixed ? .1 : 0.);
      s.h.push_back(unit.random ? .1 : 0.);
      s.open.push_back(0);
      s.random_open.push_back(Rf_asLogical(field(u, "open")) == TRUE);
      s.delta.emplace_back(unit.fixed ? unit.map.size()/unit.columns.size() : 0, 0.);
      if (unit.fixed && REAL(odds)[j] == kInf) {
        s.open.back() = 1;
        s.delta.back()[0] = std::sqrt(.1);
      }
      prior.units.push_back(unit);
    }
    Quadratic lik;
    lik.p = p;
    lik.P.assign(REAL(P), REAL(P) + p*p);
    lik.g.assign(REAL(g), REAL(g) + p);
    lik.e.assign(p, 0.);
    for (int j = 0; j < k; ++j) if (s.open[j]) {
      const Unit& unit = prior.units[j];
      for (std::size_t i = 0; i < unit.columns.size(); ++i) lik.e[unit.columns[i]] = unit.map[i]*s.delta[j][0];
    }
    Workspace w;
    Counts counts;
    bt::r::RNative rng;
    for (int iteration = 0; iteration < n; ++iteration) {
      for (int j = 0; j < k; ++j) if (prior.units[j].fixed) {
        update_fixed(prior, s, j, REAL(odds)[j], lik, rng, w, counts);
      }
      for (int j = 0; j < k; ++j) if (prior.units[j].random) {
        if (!s.random_open[j]) refresh_half(prior, s, j, false, rng, w);
        else {
          const Radial target = conditional(prior, s, j, false, true);
          s.h[j] = std::exp(2.*slice(target, .5*std::log(s.h[j]), 2., rng));
        }
      }
      refresh_closed(prior, s, rng, w);
      double* row = REAL(out) + static_cast<std::size_t>(width)*iteration;
      for (int j = 0; j < k; ++j) {
        row[j] = s.open[j];
        row[k + j] = s.f[j];
        row[2*k + j] = s.h[j];
      }
      std::copy(lik.e.begin(), lik.e.end(), row + 3*k);
      row[width - 1] = static_cast<double>(counts.accepted)/counts.proposed;
    }
  } catch (const std::exception& e) {
    std::strncpy(message, e.what(), sizeof(message) - 1);
  }
  PutRNGstate();
  UNPROTECT(1);
  if (message[0]) Rf_error("%s", message);
  return out;
}
