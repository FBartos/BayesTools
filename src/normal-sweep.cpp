// Standalone test of `Sweep::run()`.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

#include <cstring>

#include "normal_sweep.h"
#include "r_native_rng.h"

namespace {

// See `bt_normal_chain()` for the test priors and their log densities.
struct TestLaws {
  std::vector<double> log_odds, a, b;
  bt::r::RNative& rng;
  double odds(std::size_t j, const std::vector<char>&) const { return log_odds[j]; }
  double exchange(std::size_t from, std::size_t to, const std::vector<char>&) const { return log_odds[to] - log_odds[from]; }
  std::function<double(double)> prior(std::size_t k, const std::vector<char>&) const {
    return [this, k](double at) { return -2.*a[k]*at - b[k]*std::exp(-2.*at); };
  }
  void moved(std::size_t, double) const {}
  double draw(std::size_t k, const std::vector<char>&) const { return -.5*(bt::budget::log_gamma_draw(a[k], rng) - std::log(b[k])); }
};

}  // namespace

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Standalone chain for a fixed Gaussian likelihood
//'
//' Exercises `Sweep::run()` with independent inclusion and scale priors.
//'
//' @section Model and estimand of the normal chain:
//' For fixed `P`, `g` and residual `sd`, preserve the posterior of
//' `Sweep::run()`. Finite `odds` entries are independent Bernoulli log
//' odds, and ungated units are always open. For positive shape and scale
//' an explicit multiplier has \eqn{v=s^2\sim\mathrm{InvGamma}(a,b)}.
//' The stated fixed case \eqn{a=0} would give a point mass at \eqn{s=1}.
//' For latent scales `df` is positive for Student and negative for Laplace.
//'
//' @section Derivation:
//' 1. `TestLaws` returns log odds for one gate. Exchanging two gates
//'    subtracts the old log odds from the new ones.
//' 2. With `at` \eqn{t=\log s}, \eqn{dv/dt=2v} gives
//'    \deqn{p(t)=2 b^a\exp(-2at-b e^{-2t})/\Gamma(a).}
//'    `prior` omits the constant. `draw` uses
//'    \eqn{t=(\log b-\log X)/2} for \eqn{X\sim\mathrm{Gamma}(a,1)}.
//' 3. Alternate sweep directions. Each output column holds unit flags,
//'    log scales, standardized coefficients and the latent log
//'    scales as drawn by `Scale::draw()` before the sweep, in that order.
//'
//' @section What must not change:
//' `TestLaws` has no branch for that point mass. Omit a fixed multiplier
//' of one from `scales`. Latent scales use `Scale::log_density()` and
//' ignore `a` and `b`.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-normal-sweep.R`
//' * `tests/testthat/test-maths-normal-scales.R`
//' @param columns List of zero-based design indices `at`, `base`, `mean` and `raw`.
//' @param units List of vectors of zero-based column indices.
//' @param odds Log odds by unit, infinite for always open.
//' @param scales One list of `columns`, `df`, `a` and `b` per multiplier.
//' @param gram Prior Gram matrix in column order, empty for independence.
//' @param P,g Likelihood precision and score.
//' @param sd Residual standard deviation.
//' @param n_ Number of sweeps.
//' @noRd
extern "C" SEXP bt_normal_chain(SEXP columns, SEXP units, SEXP odds, SEXP scales, SEXP gram, SEXP P, SEXP g, SEXP sd, SEXP n_) {
  using namespace bt::normal;
  using bt::r::field;
  const int n = Rf_asInteger(n_), p = Rf_length(g), k = Rf_length(units), m = Rf_length(scales);
  const int q = Rf_length(field(columns, "at"));
  if (n < 1 || k < 1 || q < 1 || Rf_length(P) != p*p || Rf_length(odds) != k ||
      (Rf_length(gram) && Rf_length(gram) != q*q)) Rf_error("Invalid chain.");
  int latent = 0;
  for (int j = 0; j < m; ++j) latent += Rf_asReal(field(VECTOR_ELT(scales, j), "df")) != 0.;
  const int width = k + m + p + latent;
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, width, n));
  char message[512] = "";
  GetRNGstate();
  try {
    bt::r::RNative rng;
    Prior prior;
    State s;
    TestLaws laws{std::vector<double>(REAL(odds), REAL(odds) + k), {}, {}, rng};
    for (int c = 0; c < q; ++c) {
      Column column;
      column.at = INTEGER(field(columns, "at"))[c];
      column.base = REAL(field(columns, "base"))[c];
      column.mean = REAL(field(columns, "mean"))[c];
      column.raw = LOGICAL(field(columns, "raw"))[c] == TRUE;
      prior.columns.push_back(column);
    }
    for (int j = 0; j < k; ++j) {
      SEXP u = VECTOR_ELT(units, j);
      Unit unit;
      unit.columns.assign(INTEGER(u), INTEGER(u) + Rf_length(u));
      unit.gated = std::isfinite(laws.log_odds[j]);
      prior.units.push_back(unit);
      s.open.push_back(!unit.gated);
    }
    for (int j = 0; j < m; ++j) {
      SEXP u = VECTOR_ELT(scales, j), at = field(u, "columns");
      Scale scale;
      scale.columns.assign(INTEGER(at), INTEGER(at) + Rf_length(at));
      scale.df = Rf_asReal(field(u, "df"));
      scale.laplace = scale.df < 0.;
      laws.a.push_back(Rf_asReal(field(u, "a")));
      laws.b.push_back(Rf_asReal(field(u, "b")));
      prior.scales.push_back(scale);
      s.log_scale.push_back(0.);
    }
    prior.gram.assign(REAL(gram), REAL(gram) + Rf_length(gram));
    s.latent.assign(q, 1.);
    Quadratic lik;
    lik.p = p;
    lik.P.assign(REAL(P), REAL(P) + p*p);
    lik.g.assign(REAL(g), REAL(g) + p);
    lik.e.assign(p, 0.);
    for (int i = 0; i < n; ++i) {
      double* row = REAL(out) + static_cast<std::size_t>(width)*i;
      Sweep<TestLaws, bt::r::RNative> sweep(prior, s, lik, Rf_asReal(sd), laws, rng);
      for (int j = 0, at = k + m + p; j < m; ++j) if (prior.scales[j].latent()) row[at++] = s.log_scale[j];
      sweep.run(i % 2 == 1);
      for (int j = 0; j < k; ++j) row[j] = s.open[j];
      for (int j = 0; j < m; ++j) row[k + j] = s.log_scale[j];
      std::copy(lik.e.begin(), lik.e.end(), row + k + m);
    }
  } catch (const std::exception& e) {
    std::strncpy(message, e.what(), sizeof(message) - 1);
  }
  PutRNGstate();
  UNPROTECT(1);
  if (message[0]) Rf_error("%s", message);
  return out;
}
