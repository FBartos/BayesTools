// Standalone chain of the updates in normal_sweep.h for a fixed Gaussian
// likelihood. The package tests compare it with enumeration and numerical
// integration.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

#include <cstring>

#include "normal_sweep.h"
#include "r_native_rng.h"

namespace {

// Independent gates, and scales whose square is inverse gamma (a, b), or
// fixed at one for a = 0.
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

// columns: list(at, base, mean, raw); units: list of 0-based columns;
// scales: list of list(columns, df, a, b), with df = -1 for a Laplace prior; 'gram' has zero length for
// independent coefficients.
extern "C" SEXP bt_normal_chain(SEXP columns, SEXP units, SEXP odds, SEXP scales, SEXP gram, SEXP P, SEXP g, SEXP sd, SEXP n_) {
  using namespace bt::normal;
  using bt::r::field;
  const int n = Rf_asInteger(n_), p = Rf_length(g), k = Rf_length(units), m = Rf_length(scales);
  const int q = Rf_length(field(columns, "at"));
  if (n < 1 || k < 1 || q < 1 || Rf_length(P) != p*p || Rf_length(odds) != k ||
      (Rf_length(gram) && Rf_length(gram) != q*q)) Rf_error("Invalid chain.");
  const int width = k + m + p;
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
      Sweep<TestLaws, bt::r::RNative>(prior, s, lik, Rf_asReal(sd), laws, rng).run(i % 2 == 1);
      double* row = REAL(out) + static_cast<std::size_t>(width)*i;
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
