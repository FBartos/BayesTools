#ifndef BAYESTOOLS_NESTED_INTERCEPTS_H
#define BAYESTOOLS_NESTED_INTERCEPTS_H

#include "latent_rows.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace bt {
namespace reduced {

// Eliminate independent Gaussian intercepts, from the finest groups to
// their parents. For one group with a likelihood exp(k*a - w*a*a/2), the
// integral over a ~ N(parent,v) gives the message (k,w)/(1 + v*w) and
// the log constant (v*k*k/(1 + v*w) - log(1 + v*w))/2.
class NestedIntercepts {
  std::vector<std::vector<std::size_t>> parent_;
  struct Message { double k = 0., w = 0., fraction = 1.; };

public:
  std::vector<std::size_t> order;

  // See Score::eliminate() for the order and single-parent requirement.
  explicit NestedIntercepts(const Rows& rows) {
    for (std::size_t j = 0; j < rows.terms.size(); ++j) {
      const auto& term = rows.terms[j];
      if (term.axes != 1 || term.copies != 1 || !std::all_of(term.Z, term.Z + rows.n, [](double z) { return z == 1.; })) {
        throw std::runtime_error("A nested intercept needs one group per observation and a column of ones");
      }
      order.push_back(j);
    }
    std::stable_sort(order.begin(), order.end(), [&](auto i, auto j) { return rows.terms[i].groups > rows.terms[j].groups; });
    for (std::size_t level = 1; level < order.size(); ++level) {
      const auto& fine = rows.terms[order[level-1]];
      const auto& coarse = rows.terms[order[level]];
      parent_.emplace_back(fine.groups, coarse.groups);
      for (std::size_t i = 0; i < rows.n; ++i) {
        auto& parent = parent_.back()[idx(fine.group, i)];
        if (parent != coarse.groups && parent != idx(coarse.group, i)) throw std::runtime_error("The intercepts are not nested");
        parent = idx(coarse.group, i);
      }
    }
  }

  class Score {
    const NestedIntercepts& tree_;
    std::vector<std::vector<Message>> levels_;
    std::vector<double> variance_;

    // MODEL AND ESTIMAND: ask the maintainer before changing them.
    // Record the decision in BayesToolsVerse (.agents/decisions/).
    //' Nested Gaussian messages
    //'
    //' @section Model and estimand of nested Gaussian messages:
    //' Given coefficients, offset and independent intercepts, let a group send a kernel
    //' \eqn{\exp(ka-wa^2/2)} in its predictor increment. Its value \eqn{a} given its parent
    //' \eqn{p} is normal with mean \eqn{p} and variance `v`, or equal to \eqn{p} at zero
    //' variance. Integrate every group from `first` to the root.
    //'
    //' @section Derivation:
    //' 1. The finest groups sum row weights and residual scores
    //'    \eqn{k_i-w_i(o_i+X_i\beta)}. Only nested partitions permit one parent per group.
    //' 2. With \eqn{d=1+vw}, completing the square gives conditional mean \eqn{(p+vk)/d}
    //'    and variance \eqn{v/d}. The integrated log kernel is \eqn{(vk^2/d-\log
    //'    d)/2+kp/d-wp^2/(2d)}. Add the constant and pass \eqn{(k/d,w/d)} to the parent.
    //'    Setting \eqn{v=0} gives the identity message.
    //' 3. Every incoming score retains fraction \eqn{1/d}. The smallest surviving product
    //'    at the parent is the minimum over its children of `fraction` divided by `d`.
    //'    Since all factors are at most one, a failed prefix implies a failed path.
    //' 4. A changed loading with any product below `kPrecisionFraction` has log score minus
    //'    infinity. This applies the precision criterion of `resolved()` path by path.
    //'    Retain the current score when `trial` is false.
    //'
    //' @section What must not change:
    //' This path criterion is a numerical rejection, not an equality with the diagonal of
    //' an arbitrary design matrix. Never raise a precision or shorten a path because its
    //' gate is closed.
    //'
    //' @section Decisions:
    //' None recorded
    //'
    //' @section Checks:
    //' `maths/checks/variance-components.py` and
    //' `glmmBMA/tests/testthat/test-component-anchors.R`.
    //' @noRd
    double eliminate(std::size_t first, std::size_t end, bool trial) {
      double score = 0.;
      for (std::size_t level = first; level < end; ++level) {
        const double v = variance_[tree_.order[level]];
        const bool propagate = level + 1 < levels_.size();
        if (propagate) std::fill(levels_[level+1].begin(), levels_[level+1].end(), Message());
        for (std::size_t i = 0; i < levels_[level].size(); ++i) {
          const Message& a = levels_[level][i];
          const double d = 1. + v*a.w;
          const double fraction = a.fraction/d;
          if (trial && fraction < kPrecisionFraction) return -std::numeric_limits<double>::infinity();
          score += v*a.k*a.k/d - std::log(d);
          if (propagate) {
            Message& parent = levels_[level+1][tree_.parent_[level][i]];
            parent.fraction = std::min(parent.fraction, fraction);
            parent.k += a.k/d;
            parent.w += a.w/d;
          }
        }
      }
      return .5*score;
    }

  public:
    // See eliminate() for the score at fixed coefficients.
    Score(const NestedIntercepts& tree, const Rows& rows, const double* k, const double* w,
          const std::vector<double>& beta, const std::vector<double>& loading) : tree_(tree) {
      for (std::size_t j : tree.order) levels_.emplace_back(rows.terms[j].groups);
      for (double sd : loading) variance_.push_back(sd*sd);
      const auto& fine = rows.terms[tree.order.front()];
      for (std::size_t i = 0; i < rows.n; ++i) {
        double fixed = rows.offset[i];
        for (std::size_t c = 0; c < rows.p; ++c) fixed += rows.X[i*rows.p+c]*beta[c];
        Message& own = levels_[0][idx(fine.group, i)];
        own.k += k[i] - w[i]*fixed;
        own.w += w[i];
      }
    }

    // See eliminate() for the path calculation.
    // The finer levels contribute the same constant to every candidate.
    void prepare(std::size_t level) { eliminate(0, level, false); }
    double operator()(std::size_t level, double variance, bool trial) {
      variance_[tree_.order[level]] = variance;
      return eliminate(level, levels_.size(), trial);
    }
    void keep(std::size_t level, double variance) { variance_[tree_.order[level]] = variance; }
  };
};

// Conditional innovation of a negative binomial row. A quadratic warp
// captures skew near the mode, continued linearly beyond three SDs.
// Bounding its coefficient by .12 keeps the derivative above .28*scale.
class RowTransport {
  double mode_ = 0., scale_, skew_;

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Negative binomial innovation map
  //'
  //' @section Model and estimand of negative binomial innovation map:
  //' For one row let \eqn{\mu=\exp(\mathrm{base}+s z)}, \eqn{z\sim N(0,1)}, with loading
  //' `sd` \eqn{s} and reciprocal shape `phi` \eqn{\phi}. Construct a monotone map from a
  //' residual `a` to a proposed innovation for `ReducedSampler::dispersion()`.
  //'
  //' @section Derivation:
  //' 1. With \eqn{f=(1+\phi\mu)^{-1}}, differentiating the NB2 log likelihood plus the
  //'    normal log prior gives score \eqn{s(y-\mu)f-z} and negative curvature
  //'    \eqn{P=1+s^2(1+\phi y)\mu f^2}. Five Newton steps from zero define `mode_`. Set
  //'    `scale_` to the last \eqn{P^{-1/2}}.
  //' 2. The standardized cubic coefficient is \eqn{c=(2f-1)sP^{-1/2}(1/P-1)/6}. Perturb a
  //'    standard normal by \eqn{c(2+a^2)}. The first-order log density correction is
  //'    \eqn{ca(2+a^2)-2ca=ca^3}. Bound the proposal coefficient to \eqn{[-0.12,0.12]}.
  //' 3. Continue linearly beyond three standard units. For `b` equal to `a` clipped to
  //'    that interval, `warp` is \eqn{a+c(2+b(2a-b))}. The full map adds `mode_` after
  //'    multiplying by `scale_`. Its derivative is \eqn{P^{-1/2}(1+2cb)>0}.
  //'
  //' @section What must not change:
  //' The local approximation defines only a proposal. Both tails extend to infinity and
  //' the acceptance ratio uses the actual likelihood.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `maths/checks/variance-components.py` and
  //' `glmmBMA/tests/testthat/test-component-anchors.R`.
  //' @noRd
  double warp(double a) const {
    const double b = std::max(-3., std::min(3., a));
    return a + skew_*(2. + b*(2.*a - b));
  }

public:
  // See warp() for the mode, scale and cubic correction.
  RowTransport(double base, double sd, double phi, double y) {
    double precision = 1., f = 1.;
    for (int iter = 0; iter < 5; ++iter) {
      const double mu = std::exp(base + sd*mode_);
      f = 1./(1. + phi*mu);
      precision = 1. + sd*sd*(1. + phi*y)*mu*f*f;
      mode_ += (sd*(y - mu)*f - mode_)/precision;
    }
    scale_ = 1./std::sqrt(precision);
    skew_ = std::max(-.12, std::min(.12, (2.*f - 1.)*sd*scale_*(1./precision - 1.)/6.));
  }
  // See warp() for the full map and its derivative.
  double operator()(double a) const { return mode_ + scale_*warp(a); }
  double derivative(double a) const { return scale_*(1. + 2.*skew_*std::max(-3., std::min(3., a))); }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Inverse row transport
  //'
  //' @section Model and estimand of inverse row transport:
  //' At fixed row parameters, recover the residual `a` from an innovation `x` under the
  //' strictly increasing map of `RowTransport::warp()`.
  //'
  //' @section Derivation:
  //' 1. Standardize to `z` by subtracting the mode and dividing by the scale. Beyond the
  //'    joins solve the linear equations with slopes \eqn{1\pm6c}.
  //' 2. Inside, solve \eqn{ca^2+a=z-2c}. Rationalizing the root continuous at zero gives
  //'    \eqn{2(z-2c)/(1+\sqrt{1+4c(z-2c)})}.
  //'
  //' @section What must not change:
  //' Use the same mode, scale and skew for evaluation and inversion, including the
  //' zero-loading identity.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `maths/checks/variance-components.py` and
  //' `glmmBMA/tests/testthat/test-component-anchors.R`.
  //' @noRd
  double invert(double x) const {
    const double z = (x - mode_)/scale_;
    if (z > warp(3.)) return 3. + (z - warp(3.))/(1. + 6.*skew_);
    if (z < warp(-3.)) return -3. + (z - warp(-3.))/(1. - 6.*skew_);
    return 2.*(z - 2.*skew_)/(1. + std::sqrt(1. + 4.*skew_*(z - 2.*skew_)));
  }
};

} // namespace reduced
} // namespace bt
#endif
