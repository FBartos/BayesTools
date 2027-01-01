#ifndef BAYESTOOLS_LATENT_SHAPE_H
#define BAYESTOOLS_LATENT_SHAPE_H

#include "budget_sweep.h"
#include "latent_rows.h"

#include <distribution/Distribution.h>
#include <graph/DeterministicNode.h>
#include <graph/StochasticNode.h>
#include <rng/RNG.h>
#include <sampler/GraphView.h>

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>
#include <vector>

namespace bt {

// Updates the shape parameter of a likelihood given the linear predictor, with
// its latent variables integrated out. They must be drawn anew afterwards.
// 'node' has the prior of the shape or of a coordinate that determines it.
class ShapeStep {
  jags::StochasticNode* node_;
  const jags::Node* shape_;
  std::vector<jags::DeterministicNode*> path_;   // between both, in order of evaluation
  std::vector<double> width_;
  std::vector<int> steps_;
  reduced::ShapeProfile likelihood_;

public:
  struct Value { double coordinate, shape; };

  // See draw() for the map from the primitive to the likelihood shape.
  ShapeStep(jags::StochasticNode* node, const jags::Node* shape, const jags::Graph& graph, unsigned int chains)
      : node_(node), shape_(shape), width_(chains, 1.), steps_(chains, 0) {
    const jags::GraphView below(std::vector<jags::StochasticNode*>(1, node), graph);
    std::set<const jags::Node*> used = {shape};
    for (auto child = below.deterministicChildren().rbegin(); child != below.deterministicChildren().rend(); ++child) {
      if (!used.count(*child)) continue;
      path_.insert(path_.begin(), *child);
      used.insert((*child)->parents().begin(), (*child)->parents().end());
    }
    if (node->length() != 1 || shape->length() != 1 || (shape != node && path_.empty()))
      throw std::runtime_error("The shape of the likelihood needs one parameter with a prior");
  }

  // After draw(), the profile holds the current predictor. Reuse its
  // ordering of the rows for the proposed predictor and shape.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Likelihood ratio for a changed shape
  //'
  //' @section Model and estimand of likelihood ratio for a changed shape:
  //' Given negative binomial observations and two predictors, evaluate the log likelihood
  //' at the new predictor and shape minus that at the previous predictor and shape, with
  //' the augmentation integrated out.
  //'
  //' @section Derivation:
  //' 1. Read the profile at `before` while it still contains the original predictor from
  //'    `ShapeStep::draw()`.
  //' 2. Load the proposed `eta` at unit scale, score `after` and subtract the original
  //'    value.
  //'
  //' @section What must not change:
  //' The order of evaluation matters. Include the shape-dependent normalizers. The
  //' proposal and prior terms belong to `ReducedSampler::dispersion()`.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-latent-sampler.R` and `tests/testthat/test-latent-rows.R`.
  //' @noRd
  double change(const reduced::Rows& rows, const std::vector<double>& eta, double before, double after) {
    const double from = likelihood_(before);
    likelihood_.load(rows, eta.data(), 1.);
    return likelihood_(after) - from;
  }

  // The nodes keep their values.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Conditional shape draw
  //'
  //' @section Model and estimand of conditional shape draw:
  //' For negative binomial or Student rows, hold `eta` and residual scale `sd` fixed.
  //' Target the posterior of the primitive graph node \eqn{x} that determines the shape
  //' \eqn{a(x)}, with density \eqn{p_X(x)\prod_i f(y_i\mid\eta_i,s,a(x))} under
  //' `bt_latent_gaussian()`.
  //'
  //' @section Derivation:
  //' 1. Load the observed row likelihood in `likelihood_`. The dependency path computes
  //'    the shape from the node, including a reciprocal when required.
  //' 2. If support is nonnegative, set \eqn{x=e^t} and add `at` \eqn{=t} to the node log
  //'    prior for the Jacobian. Otherwise slice directly in \eqn{x}. Reject trials
  //'    outside the support or with invalid shape.
  //' 3. Use `budget::slice()` at fixed width and retain both coordinate and shape.
  //'    Restore the graph until the caller writes the complete update. Adapt the width
  //'    only during adaptation.
  //'
  //' @section What must not change:
  //' The primitive node already carries its own prior. Do not apply a second change of
  //' measure for the deterministic shape. Refresh latent rows after the draw.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-latent-sampler.R` and `tests/testthat/test-latent-rows.R`.
  //' @noRd
  Value draw(unsigned int chain, const reduced::Rows& rows, const std::vector<double>& eta, double sd, bool adapt, jags::RNG& rng) {
    if (likelihood_.empty()) likelihood_ = reduced::ShapeProfile(rows);
    likelihood_.load(rows, eta.data(), sd);
    const double start = *node_->value(chain);
    double lower, upper;
    node_->support(&lower, &upper, 1, chain);
    const bool positive = lower >= 0.;
    const auto set = [&](double x) {
      node_->setValue(&x, 1, chain);
      for (jags::DeterministicNode* child : path_) child->deterministicSample(chain);
      return *shape_->value(chain);
    };
    const auto density = [&](double at) {
      const double x = positive ? std::exp(at) : at;
      if (!(x > lower && x < upper)) return -budget::kInf;
      const double shape = set(x);
      if (!(shape > 0. && std::isfinite(shape))) return -budget::kInf;
      const double value = node_->logDensity(chain, jags::PDF_PRIOR) + (positive ? at : 0.) +
                           likelihood_(shape);
      return std::isnan(value) ? -budget::kInf : value;
    };
    const double from = positive ? std::log(start) : start, to = budget::slice(density, from, width_[chain], rng);
    if (adapt && steps_[chain] < 5000) {
      ++steps_[chain];
      width_[chain] += (3.*std::abs(to - from) - width_[chain])/std::min(100, steps_[chain] + 5);
    }
    Value out;
    out.coordinate = positive ? std::exp(to) : to;
    out.shape = set(out.coordinate);
    set(start);
    return out;
  }
};

} // namespace bt
#endif
