#ifndef BAYESTOOLS_JOINT_GATES_H
#define BAYESTOOLS_JOINT_GATES_H

#include "bt_sampler_plan.h"
#include "gaussian_joint.h"
#include <distribution/ScalarDist.h>
#include <graph/DeterministicNode.h>
#include <graph/Graph.h>
#include <graph/StochasticNode.h>
#include <rng/RNG.h>
#include <sampler/GraphView.h>
#include <sampler/Sampler.h>
#include <algorithm>
#include <limits>
#include <memory>
#include <unordered_set>

namespace bt {

// At a held selection label, propose all location switches and their
// coefficients together. Shift the sampled intercepts to compensate.
// The quadratic below is a proposal only. The graph supplies the target.
class JointGates final : public jags::Sampler {
  using Vec = std::vector<double>;
  using Index = std::size_t;
  struct Cell {
    gaussian_detail::Conditional fit{};
    double mass = 0.;  // log mass relative to all switches off
  };

  std::unique_ptr<jags::Sampler> first_;
  JointGatePlan plan_;
  const Index n_, p_;
  Index effects_ = 0;
  std::vector<Index> offset_;
  Vec prior_;
  std::unique_ptr<jags::GraphView> view_;
  std::vector<unsigned> checks_;

  // With the fixed loadings Z and precision P, approximate
  // H = (I + Z'PZ)^-1 Z'PX and W = X - ZH by block Gauss-Seidel.
  // The number of passes is fixed and is the same in both directions.
  void directions(Vec& H, Vec& W, const Vec& P, unsigned chain) const {
    const int passes = plan_.sizes.size() > 1 ? 4 : 1;
    for (int pass = 0; pass < passes; ++pass) {
      for (Index t = 0; t < plan_.sizes.size(); ++t) {
        const double s = plan_.loadings[t].read_scalar(chain);
        const Index groups = plan_.sizes[t];
        const int* group = plan_.membership.data() + n_*t;
        Vec den(groups, 1.);
        for (Index i = 0; i < n_; ++i) den[group[i]] += P[i]*s*s;
        for (Index j = 0; j < p_; ++j) {
          double* h = H.data() + j*effects_ + offset_[t];
          double* x = W.data() + j*n_;
          Vec sum(groups);
          for (Index i = 0; i < n_; ++i) {
            x[i] += s*h[group[i]];
            sum[group[i]] += s*P[i]*x[i];
          }
          for (Index b = 0; b < groups; ++b) h[b] = sum[b]/den[b];
          for (Index i = 0; i < n_; ++i) x[i] -= s*h[group[i]];
        }
      }
    }
  }

  // First two derivatives of a selected normal row, in outcome units.
  void row(Index i, double mu, double precision, const Vec& w, double& score, double& info) const {
    const double root = std::sqrt(precision);
    double mass = w.back(), d = 0., dd = 0.;
    for (Index j = 0; j < plan_.cuts.size(); ++j) {
      if (w[j] == w[j+1]) continue;
      const double t = (plan_.sign*mu - plan_.cuts[j]*plan_.se[i])*root;
      const double f = (w[j] - w[j+1])*.3989422804014327*std::exp(-.5*t*t);
      mass += (w[j] - w[j+1])*.5*std::erfc(-t/std::sqrt(2.));
      d += f;
      dd -= t*f;
    }
    // If the local approximation fails, keep the ordinary Gaussian
    // score and curvature at this same, direction-independent anchor.
    score = precision*(plan_.y[i] - mu);
    info = precision;
    if (!(mass > 0.)) return;
    const double slope = plan_.sign*root*d/mass;
    const double curvature = precision*(1. + dd/mass) - slope*slope;
    if (curvature > 0. && std::isfinite(curvature) && std::isfinite(slope)) {
      score -= slope;
      info = curvature;
    }
  }

  // Condition on one pattern. Integrating active normal coefficients
  // adds their precision determinant and the squared triangular solve.
  Cell condition(unsigned mask, const Vec& Q, const Vec& h) const {
    Cell cell;
    auto& fit = cell.fit;
    for (Index j = 0; j < p_; ++j) if (mask & (1u << j)) fit.active.push_back(j);
    const Index d = fit.active.size();
    fit.lower.resize(d*d);
    fit.mode.resize(d);
    for (Index a = 0; a < d; ++a) {
      const Index j = fit.active[a];
      double* l = fit.lower.data() + a*d;
      double rhs = h[j], diag = Q[j*p_+j];
      for (Index b = 0; b < a; ++b) {
        const double* previous = fit.lower.data() + b*d;
        double entry = Q[j*p_+fit.active[b]];
        for (Index k = 0; k < b; ++k) entry -= l[k]*previous[k];
        l[b] = entry/previous[b];
        diag -= l[b]*l[b];
        rhs -= l[b]*fit.mode[b];
      }
      l[a] = std::sqrt(diag + prior_[j]);
      fit.mode[a] = rhs/l[a];
      cell.mass += .5*(fit.mode[a]*fit.mode[a] + std::log(prior_[j])) - std::log(l[a]);
    }
    gaussian_detail::require_finite(cell.mass);
    return cell;
  }

  Vec solve(const Cell& cell, jags::RNG* rng) const {
    Vec beta(p_), x = cell.fit.mode;
    if (rng) for (Index j = x.size(); j-- > 0;) x[j] += rng->normal();
    gaussian_detail::solve_transpose(cell.fit, x);
    for (Index j = 0; j < x.size(); ++j) {
      gaussian_detail::require_finite(x[j]);
      beta[cell.fit.active[j]] = x[j];
    }
    return beta;
  }

  void propose(unsigned chain, jags::RNG& rng, const Vec& P, const Vec& weights) {
    Vec old(plan_.nodes.size()), offset;
    view_->getValue(old, chain);
    plan_.mean.read(chain, offset);
    Vec H(p_*effects_), W = plan_.X, beta(p_), u(old.begin()+2*p_, old.end());
    directions(H, W, P, chain);

    // Keep u = z + H beta fixed. The shear has unit Jacobian. At any
    // other beta the outcome mean is offset + W beta.
    for (Index j = 0; j < p_; ++j) {
      beta[j] = old[p_+j] ? old[j] : 0.;
      for (Index k = 0; k < effects_; ++k) u[k] += H[j*effects_+k]*beta[j];
      for (Index i = 0; i < n_; ++i) offset[i] -= W[j*n_+i]*beta[j];
    }
    Vec zQ(p_*p_), zh(p_);
    for (Index j = 0; j < p_; ++j) {
      for (Index k = 0; k < effects_; ++k) zh[j] += H[j*effects_+k]*u[k];
      for (Index l = 0; l <= j; ++l) {
        for (Index k = 0; k < effects_; ++k) zQ[j*p_+l] += H[j*effects_+k]*H[l*effects_+k];
      }
    }

    // One ordinary Gaussian fit, followed by two local approximations
    // with all gates open. Both directions therefore use the same anchors.
    const unsigned patterns = 1u << p_;
    Vec Q, h, center(p_);
    // The telescoping mass can lose all precision for near-zero weights.
    // Choose the ordinary proposal from the held weights alone. The graph
    // still evaluates the exact selection likelihood in either case.
    const auto range = std::minmax_element(weights.begin(), weights.end());
    const double threshold = (*range.second) * std::sqrt(std::numeric_limits<double>::epsilon());
    const int refinements = *range.first > threshold ? 2 : 0;
    for (int step = 0; step <= refinements; ++step) {
      Q = zQ;
      h = zh;
      for (Index i = 0; i < n_; ++i) {
        double x = 0., g = P[i]*(plan_.y[i] - offset[i]), v = P[i];
        if (step) {
          for (Index j = 0; j < p_; ++j) x += W[j*n_+i]*center[j];
          row(i, offset[i]+x, P[i], weights, g, v);
        }
        for (Index j = 0; j < p_; ++j) {
          h[j] += W[j*n_+i]*(g + v*x);
          for (Index l = 0; l <= j; ++l) Q[j*p_+l] += W[j*n_+i]*v*W[l*n_+i];
        }
      }
      if (step < refinements) center = solve(condition(patterns-1, Q, h), nullptr);
    }

    std::vector<Cell> cells;
    cells.reserve(patterns);
    double largest = 0., total = 0.;
    for (unsigned m = 0; m < patterns; ++m) {
      cells.push_back(condition(m, Q, h));
      largest = std::max(largest, cells.back().mass);
    }
    for (const Cell& cell : cells) total += std::exp(cell.mass - largest);
    double q = rng.uniform()*total;
    unsigned mask = 0;
    while (mask+1 < patterns && (q -= std::exp(cells[mask].mass-largest)) > 0.) ++mask;
    Vec next = old, proposed = solve(cells[mask], &rng);
    for (Index j = 0; j < p_; ++j) {
      next[p_+j] = (mask >> j) & 1;
      next[j] = next[p_+j] ? proposed[j] : rng.normal()/std::sqrt(prior_[j]);
      for (Index k = 0; k < effects_; ++k) next[2*p_+k] += H[j*effects_+k]*(beta[j]-proposed[j]);
    }

    // The priors of the gates, the raw coefficients (including dormant
    // ones) and z cancel in the proposal ratio. Subtract just the change
    // of the surrogate log likelihood from the exact graph difference.
    double approx = 0.;
    for (Index j = 0; j < p_; ++j) {
      approx += (h[j]-zh[j])*(proposed[j]-beta[j]);
      for (Index l = 0; l <= j; ++l) {
        approx -= (l == j ? .5 : 1.)*(Q[j*p_+l]-zQ[j*p_+l])*(proposed[j]*proposed[l]-beta[j]*beta[l]);
      }
    }
    gaussian_detail::require_finite(approx);
    const double before = view_->logLikelihood(chain);
    view_->setValue(next, chain);
    if (checks_[chain] < 20) {
      ++checks_[chain];
      Vec actual;
      plan_.mean.read(chain, actual);
      for (Index i = 0; i < n_; ++i) {
        double expected = offset[i];
        for (Index j = 0; j < p_; ++j) expected += W[j*n_+i]*proposed[j];
        if (!(std::abs(expected-actual[i]) <= 1e-8*(1.+std::abs(expected)))) {
          throw std::runtime_error("The joint gate predictor does not match the model");
        }
      }
    }
    const double diff = view_->logLikelihood(chain) - before - approx;
    if (std::isnan(diff)) throw std::runtime_error("Undefined acceptance ratio for the joint gate proposal");
    if (!(std::log(rng.uniform()) < diff)) view_->setValue(old, chain);
  }

public:
  JointGates(std::unique_ptr<jags::Sampler> first, const JointGatePlan& plan, const jags::Graph& graph, unsigned chains)
    : Sampler(new jags::GraphView(first->nodes(), graph, true)), first_(std::move(first)),
      plan_(plan), n_(plan.y.size()), p_(n_ ? plan.X.size()/n_ : 0), checks_(chains) {
    const Index terms = plan_.sizes.size();
    if (!terms || !p_ || p_ > 5 || plan_.X.size() != n_*p_ || plan_.se.size() != n_ ||
        plan_.membership.size() != n_*terms || plan_.loadings.size() != terms ||
        plan_.mean.len != n_ || plan_.precision.len != n_ || plan_.branch.len != 1 ||
        plan_.labels.empty() || plan_.labels.size() != plan_.weights.size() || std::abs(plan_.sign) != 1.) {
      throw std::runtime_error("Invalid joint gate declaration");
    }
    plan_.mean.validate_informative(graph);
    plan_.precision.validate_informative(graph);
    plan_.branch.validate_informative(graph);
    for (const auto& w : plan_.weights) {
      if (w.len != plan_.cuts.size()+1) throw std::runtime_error("Missing selection weights for joint gates");
      w.validate_informative(graph);
    }
    for (Index t = 0; t < terms; ++t) {
      offset_.push_back(effects_);
      plan_.loadings[t].validate_informative(graph);
      if (plan_.sizes[t] < 1 || plan_.loadings[t].len != 1) throw std::runtime_error("Invalid gate loading");
      effects_ += plan_.sizes[t];
      for (Index i = 0; i < n_; ++i) {
        int& group = plan_.membership[i+t*n_];
        if (group < 1 || group > plan_.sizes[t]) throw std::runtime_error("Invalid gate grouping");
        --group;
      }
    }
    if (plan_.nodes.size() != effects_ + 2*p_) throw std::runtime_error("Missing joint gate nodes");
    std::unordered_set<jags::StochasticNode*> seen;
    for (Index j = 0; j < plan_.nodes.size(); ++j) {
      auto* node = plan_.nodes[j];
      const auto& parents = node->parents();
      if (!seen.insert(node).second || !graph.contains(node) || node->length() != 1 || jags::isBounded(node)) {
        throw std::runtime_error("Joint gates need distinct unbounded scalar sites in the data graph");
      }
      if (j >= p_ && j < 2*p_) {
        if (node->distribution()->name() != "dbern" || !parents[0]->isFixed() || parents[0]->value(0)[0] != .5) {
          throw std::runtime_error("Joint gates need independent Bernoulli(0.5) switches");
        }
      } else {
        if (node->distribution()->name() != "dnorm" || !parents[0]->isFixed() ||
            !parents[1]->isFixed() || parents[0]->value(0)[0] != 0.) {
          throw std::runtime_error("Joint gates need independent centred normal slabs and innovations");
        }
        const double precision = parents[1]->value(0)[0];
        if (j < p_) prior_.push_back(precision);
        else if (precision != 1.) throw std::runtime_error("Joint gates need standard normal innovations");
      }
    }
    view_ = std::make_unique<jags::GraphView>(plan_.nodes, graph, true);
    // The branch and all inputs to the proposal except the predictor
    // must stay fixed when the coordinates of the block change.
    const auto& children = view_->deterministicChildren();
    std::unordered_set<const jags::Node*> changed(children.begin(), children.end());
    changed.insert(plan_.nodes.begin(), plan_.nodes.end());
    auto fixed = [&](const NodeRef& ref) {
      for (const auto* node : ref.subset->nodes()) {
        if (changed.count(node)) throw std::runtime_error("Joint gates change a proposal input: " + ref.expr);
      }
    };
    fixed(plan_.branch);
    fixed(plan_.precision);
    for (const auto& w : plan_.weights) fixed(w);
    for (const auto& loading : plan_.loadings) fixed(loading);
  }

  void update(unsigned chain, jags::RNG* rng) override {
    first_->update(chain, rng);
    const double label = plan_.branch.read_scalar(chain);
    const auto it = std::find(plan_.labels.begin(), plan_.labels.end(), label);
    if (it == plan_.labels.end()) return;
    Vec weights, precision;
    plan_.weights[it - plan_.labels.begin()].read(chain, weights);
    plan_.precision.read(chain, precision);
    propose(chain, *rng, precision, weights);
  }
  void adaptOff() override { first_->adaptOff(); }
  bool checkAdaptation() const override { return first_->checkAdaptation(); }
  bool isAdaptive() const override { return first_->isAdaptive(); }
  std::string name() const override { return first_->name(); }
};

}  // namespace bt
#endif
