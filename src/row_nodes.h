#ifndef BAYESTOOLS_ROW_NODES_H
#define BAYESTOOLS_ROW_NODES_H

#include "row_updates.h"

#include <distribution/VectorDist.h>
#include <function/VectorFunction.h>
#include <rng/RNG.h>
#include <util/nainf.h>

// A row likelihood with predictors and optional scalars (row_families.h).
// The standard normal innovations of the group effects are a part of the state.
//   effect ~ dbtnormals(index[])
//   eta    <- btpredict(beta[], sd, loadings[], effect[], rows[])
//   zero    ~ dbtrows(eta[], scalar[], data[])
// 'sd' is the unit of the loadings. 'eta' stacks the linear predictors, and
// 'scalar' has all other parameters.
namespace bt {
namespace rows {

using Args = std::vector<const double*>;
using Lengths = std::vector<unsigned long>;

inline bool finite(const double* x, unsigned long n) {
  return std::all_of(x, x + n, [](double v) { return std::isfinite(v); });
}

class Predict final : public jags::VectorFunction {
public:
  Predict() : VectorFunction("btpredict", 5) {}
  bool checkParameterFixed(std::vector<bool> const& mask) const override { return mask[4]; }
  bool checkParameterLength(const Lengths& len) const override {
    return len[0] > 0 && len[1] == 1 && len[2] > 0 && len[3] > 0 && len[4] >= reduced::kRows;
  }
  unsigned long length(const Lengths&, const Args& arg) const override { return reduced::Plan::at(arg[4], 1); }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Realized predictor in the row graph
  //'
  //' `btpredict` supplies one parameter of `.rows_code()`.
  //'
  //' @section Model and estimand of the JAGS predictor vector:
  //' Given coefficients, loadings and innovations in `bt_rows()`, return
  //' the length-\eqn{n} predictor on the link scale, including the offset.
  //' Fitting and replay use the same function.
  //'
  //' @section Derivation:
  //' 1. Read the packed design from `arg[4]`. Pass the coefficients, unit,
  //'    stacked factors and innovations (`arg[0]` through `arg[3]`) to
  //'    `bt::reduced::linear_predictor()` for the group expansion.
  //' 2. Copy `eta` in observation order. `.rows_code()` stacks these vectors
  //'    by predictor before the family applies its links.
  //'
  //' @section What must not change:
  //' Only the random contribution takes the unit `sd`. A placeholder
  //' effect for an empty design contributes nothing.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-rows.R`
  //' * `tests/testthat/test-maths-row-gates.R`
  //' @noRd
  void evaluate(double* value, const Args& arg, const Lengths& len) const override {
    const reduced::Rows rows(arg[4], len[4]);
    std::size_t loads = 0;
    for (const reduced::RowTerm& t : rows.terms) loads += t.loads();
    if (len[0] != rows.p || len[2] != std::max<std::size_t>(loads, 1) || len[3] != std::max<std::size_t>(rows.K, 1)) {
      throw std::domain_error("Inconsistent linear predictor.");
    }
    std::vector<double> eta;
    reduced::linear_predictor(rows, arg[0], *arg[1], arg[2], arg[3], eta);
    std::copy(eta.begin(), eta.end(), value);
  }
};

class Density final : public jags::VectorDist {
public:
  Density() : VectorDist("dbtrows", 3) {}
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  bool checkParameterLength(const Lengths& len) const override { return len[0] > 0 && len[1] > 0 && len[2] > Data::kHeader; }
  bool checkParameterValue(const Args& par, const Lengths& len) const override { return finite(par[0], len[0]) && finite(par[1], len[1]); }
  unsigned long length(const Lengths&) const override { return 1; }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Joint log likelihood of the observed rows
  //'
  //' `dbtrows` attaches one observation factor to the JAGS graph.
  //'
  //' @section Model and estimand of the JAGS row score:
  //' Given the realized predictors and scalars of `.rows_code()`, return
  //' the joint log likelihood of the responses with its order factor
  //' \eqn{C}. The observed zero is a placeholder. The node contributes
  //' \eqn{-2\ell} to the deviance and returns \eqn{\ell} to JAGS.
  //'
  //' @section Derivation:
  //' 1. `bt::rows::Data::gather()` assembles the parameters from `par[0]`
  //'    and `par[1]` using the links and sources in `par[2]`.
  //' 2. For row log density or log mass \eqn{\ell_i} on the response scale,
  //'    `bt::rows::log_density()` omits the data constant \eqn{c_i}.
  //'    `.rows_code()` packs \eqn{c_i+1_{i=1}\log C} in `data.constant`.
  //' \deqn{\ell=\sum_i[(\ell_i-c_i)+c_i]+\log C.}
  //'
  //' @section What must not change:
  //' Keep all constants for every density mode. Add the threshold factor
  //' once, even on replay. The innovation prior belongs to another node.
  //' An undefined sum gives log score \eqn{-\infty}.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-rows.R`
  //' * `tests/testthat/test-maths-likelihood-kernels.R`
  //' @noRd
  double logDensity(const double*, jags::PDFType, const Args& par, const Lengths& len) const override {
    const Data data(par[2], len[2]);
    Vec eta;
    data.gather(par[0], len[0], par[1], len[1], eta);
    double sum = 0.;
    for (std::size_t i = 0; i < data.n; ++i) sum += log_density(data, i, eta.data() + i*data.m) + data.constant[i];
    return std::isnan(sum) ? JAGS_NEGINF : sum;
  }
  void randomSample(double*, const Args&, const Lengths&, jags::RNG*) const override {
    throw std::logic_error("dbtrows requires observed data");
  }
  void support(double* lower, double* upper, const Args&, const Lengths&) const override {
    lower[0] = JAGS_NEGINF;
    upper[0] = JAGS_POSINF;
  }
};

class Normals final : public jags::VectorDist {
public:
  Normals() : VectorDist("dbtnormals", 1) {}
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  bool checkParameterLength(const Lengths& len) const override { return len[0] > 0; }
  bool checkParameterValue(const Args&, const Lengths&) const override { return true; }
  unsigned long length(const Lengths& len) const override { return len[0]; }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Joint prior of the group innovations
  //'
  //' `dbtnormals` supplies the stochastic effects in `.rows_code()`.
  //'
  //' @section Model and estimand of the JAGS innovation vector:
  //' For \eqn{K} independent standard normal innovations, draw the vector
  //' or return its normalized joint log density at `x`.
  //'
  //' @section Derivation:
  //' 1. `len[0]` gives \eqn{K}. `randomSample` draws one independent
  //'    standard normal per entry, with groups varying fastest.
  //' 2. Sum the scalar log densities, including `kLogTwoPi` in each.
  //' \deqn{\log\varphi_K(x)=-\tfrac12\left(x^\top x+K\log(2\pi)\right).}
  //'
  //' @section What must not change:
  //' The indices specify length only. Loadings act in the predictor.
  //' There is no scale Jacobian in innovation coordinates and no prior
  //' contribution to the observed deviance.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-rows.R`
  //' * `tests/testthat/test-maths-row-gates.R`
  //' @noRd
  double logDensity(const double* x, jags::PDFType, const Args&, const Lengths& len) const override {
    double sum = 0.;
    for (unsigned long i = 0; i < len[0]; ++i) sum -= .5*(x[i]*x[i] + kLogTwoPi);
    return sum;
  }
  // Draws from the law in `Normals::logDensity()`.
  void randomSample(double* x, const Args&, const Lengths& len, jags::RNG* rng) const override {
    for (unsigned long i = 0; i < len[0]; ++i) x[i] = rng->normal();
  }
  void support(double* lower, double* upper, const Args&, const Lengths& len) const override {
    std::fill(lower, lower + len[0], JAGS_NEGINF);
    std::fill(upper, upper + len[0], JAGS_POSINF);
  }
};

} // namespace rows
} // namespace bt
#endif
