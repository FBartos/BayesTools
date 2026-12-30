#ifndef BAYESTOOLS_ROW_NODES_H
#define BAYESTOOLS_ROW_NODES_H

#include "row_updates.h"

#include <distribution/VectorDist.h>
#include <function/VectorFunction.h>
#include <rng/RNG.h>
#include <util/nainf.h>

// A likelihood whose parameters all have a linear predictor (row_families.h).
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
  // Predictor in .rows_code() via bt::reduced::linear_predictor().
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
  // Joint observation factor in .rows_code() via bt::rows::log_density().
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
  // Innovation log density in .rows_code().
  double logDensity(const double* x, jags::PDFType, const Args&, const Lengths& len) const override {
    double sum = 0.;
    for (unsigned long i = 0; i < len[0]; ++i) sum -= .5*(x[i]*x[i] + kLogTwoPi);
    return sum;
  }
  // Independent standard normal innovations of .rows_code().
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
