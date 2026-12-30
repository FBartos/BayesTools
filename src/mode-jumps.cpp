// Jumps between the models of a mixture. A cell is one state of all switches,
// the inclusion indicators and the label of a branch. Every cell has a normal
// approximation of its posterior in unbounded coordinates, found once per
// session from starting values that do not depend on the chain. A jump draws a
// cell and then all parameters of that cell, and accepts them by the density of
// the model (independence Metropolis-Hastings). Parameters that are out of the
// model in the new state come from their prior, which cancels in the ratio.
//
// The approximations are fitted with all switches of plain location parameters
// open. Conditioning on zero gives the other states, and the states with a
// noticeable weight are then fitted themselves. With cluster innovations
// every state is fitted separately. A cell without a usable
// approximation is left out: the other samplers still visit it.
#include "mode_jumps.h"

#include <distribution/Distribution.h>
#include <graph/StochasticNode.h>
#include <rng/RNG.h>
#include <sampler/GraphView.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace bt {
namespace {

using jags::GraphView;
using jags::RNG;
using jags::StochasticNode;
using Vec = std::vector<double>;

constexpr double inf = std::numeric_limits<double>::infinity();
constexpr double log_2pi = 1.8378770664093453;

// Sizes that keep the preparation short in comparison to the sampling
constexpr std::size_t max_fits = 100;     // approximations fitted from the start
constexpr std::size_t max_refits = 100;   // and further ones by their weight
constexpr std::size_t max_cells = 10000;
constexpr double refit_range = 11.5;      // log weight below the largest one
constexpr double drop_range = 14.0;

// Shares of the components of the proposal: the approximation, the same with
// twice the SDs, and the prior of the parameters with one finite bound.
constexpr double narrow_share = 0.85, wide_share = 0.10, prior_share = 0.05;

// Lower triangle by row of the factor of a symmetric matrix
bool cholesky(Vec& L, std::size_t p) {
  for (std::size_t i = 0; i < p; ++i) for (std::size_t j = 0; j <= i; ++j) {
    double v = L[i*p + j];
    for (std::size_t k = 0; k < j; ++k) v -= L[i*p + k]*L[j*p + k];
    if (i == j) {
      if (!(v > 1e-12) || !std::isfinite(v)) return false;
      v = std::sqrt(v);
    } else {
      v /= L[j*p + j];
    }
    L[i*p + j] = v;
  }
  return true;
}

void solve_lower(const Vec& L, std::size_t p, Vec& x) {
  for (std::size_t i = 0; i < p; ++i) {
    for (std::size_t j = 0; j < i; ++j) x[i] -= L[i*p + j]*x[j];
    x[i] /= L[i*p + i];
  }
}

void solve_upper(const Vec& L, std::size_t p, Vec& x) {
  for (std::size_t i = p; i-- > 0;) {
    for (std::size_t j = i + 1; j < p; ++j) x[i] -= L[j*p + i]*x[j];
    x[i] /= L[i*p + i];
  }
}

double log_sum(double a, double b) {
  const double top = std::max(a, b);
  return top == -inf ? -inf : top + std::log(std::exp(a - top) + std::exp(b - top));
}

// A normal law with the precision LL', or without precision a constant 1
struct Normal {
  std::size_t p = 0;
  Vec mean, factor;
  double constant = 0.0;

  bool set(Vec center, Vec precision) {
    p = center.size();
    mean = std::move(center);
    factor = std::move(precision);
    if (!cholesky(factor, p)) return false;
    constant = -0.5*log_2pi*static_cast<double>(p);
    for (std::size_t i = 0; i < p; ++i) constant += std::log(factor[i*p + i]);
    return std::isfinite(constant);
  }
  double square(const Vec& u) const {
    double total = 0.0;
    for (std::size_t i = 0; i < p; ++i) {
      double v = 0.0;
      for (std::size_t j = i; j < p; ++j) v += factor[j*p + i]*(u[j] - mean[j]);
      total += v*v;
    }
    return total;
  }
  Vec draw(double scale, RNG& rng) const {
    Vec u(p);
    for (double& v : u) v = scale*rng.normal();
    solve_upper(factor, p, u);
    for (std::size_t i = 0; i < p; ++i) u[i] += mean[i];
    return u;
  }
};

enum class Chart { kReal, kLower, kUpper, kInterval, kSimplex };

struct Coordinate {
  StochasticNode* node = nullptr;
  std::size_t at = 0;                 // position of its values in the state
  std::size_t size = 1;               // unbounded coordinates
  Chart chart = Chart::kReal;
  double lower = -inf, upper = inf;
  double start = 0.0, scale = 1.0;    // on the unbounded scale
  int owner = -1;                     // switch that takes it out of the model
  std::vector<int> levels;            // of this switch that keep it in

  bool half() const { return chart == Chart::kLower || chart == Chart::kUpper; }
};

struct Cell {
  Vec state;                          // of the switches
  std::vector<std::size_t> active;    // coordinates of the model
  std::vector<std::size_t> half;      // unbounded coordinates with one finite bound
  std::vector<std::size_t> rest;
  Normal fit;
  Normal others;                      // the law of 'rest' alone
  double log_weight = -inf;
};

class ModeJumps {
  std::unique_ptr<GraphView> view_;
  std::shared_ptr<const JumpPlanData::Clusters> clusters_;
  std::size_t first_innovation_ = 0;
  std::vector<StochasticNode*> switches_;
  std::vector<std::size_t> switch_at_;
  std::vector<int> first_level_, levels_;
  std::vector<Coordinate> coordinates_;
  std::map<Vec, std::size_t> index_;  // by state of the switches
  std::vector<Cell> cells_;
  Vec cumulative_;
  bool built_ = false;
  bool usable_ = true;

  struct Point {
    double density = -inf;  // log density in the unbounded coordinates, without parameters out of the model
    Vec prior;              // log prior of every coordinate in 'half'
  };

  // The unobserved stochastic nodes that a node depends on directly
  static std::set<const jags::Node*> sources(const jags::Node* node) {
    std::set<const jags::Node*> out, seen;
    std::vector<const jags::Node*> pending(node->parents().begin(), node->parents().end());
    while (!pending.empty()) {
      const jags::Node* next = pending.back();
      pending.pop_back();
      if (next->isFixed() || !seen.insert(next).second) continue;
      if (next->isStochastic()) out.insert(next);
      else pending.insert(pending.end(), next->parents().begin(), next->parents().end());
    }
    return out;
  }

  // The proposals and the draws of parameters out of the model are valid only
  // if priors depend on switches alone, and the same in every chain only if
  // nothing else that is sampled enters the likelihood
  bool self_contained() const {
    std::set<const jags::Node*> own(switches_.begin(), switches_.end());
    auto within = [&](const jags::Node* node) {
      const std::set<const jags::Node*> parents = sources(node);
      return std::includes(own.begin(), own.end(), parents.begin(), parents.end());
    };
    if (!std::all_of(switches_.begin(), switches_.end(), within)) return false;
    for (const Coordinate& each : coordinates_) if (!within(each.node)) return false;
    for (const Coordinate& each : coordinates_) own.insert(each.node);
    if (clusters_) own.insert(clusters_->innovations.begin(), clusters_->innovations.end());
    for (const StochasticNode* child : view_->stochasticChildren()) if (!child->isFixed() || !within(child)) return false;
    return true;
  }

  Vec state_of(const Vec& x) const {
    Vec state(switches_.size());
    for (std::size_t s = 0; s < state.size(); ++s) state[s] = x[switch_at_[s]];
    return state;
  }

  void activate(Cell& cell) const {
    cell.active.clear(); cell.half.clear(); cell.rest.clear();
    std::size_t k = 0;
    for (std::size_t c = 0; c < coordinates_.size(); ++c) {
      const Coordinate& own = coordinates_[c];
      if (own.owner >= 0 && std::find(own.levels.begin(), own.levels.end(), static_cast<int>(cell.state[own.owner])) == own.levels.end()) continue;
      cell.active.push_back(c);
      for (std::size_t j = 0; j < own.size; ++j, ++k) (own.half() ? cell.half : cell.rest).push_back(k);
    }
  }

  // The unbounded coordinates of a cell from the values x, or false at the
  // edge of the support
  bool to_unbounded(const Cell& cell, const Vec& x, Vec& u) const {
    u.clear();
    for (std::size_t c : cell.active) {
      const Coordinate& own = coordinates_[c];
      const double v = x[own.at];
      switch (own.chart) {
        case Chart::kReal: u.push_back(v); break;
        case Chart::kLower: u.push_back(std::log(v - own.lower)); break;
        case Chart::kUpper: u.push_back(std::log(own.upper - v)); break;
        case Chart::kInterval: u.push_back(std::log(v - own.lower) - std::log(own.upper - v)); break;
        case Chart::kSimplex:
          for (std::size_t j = 0; j < own.size; ++j) u.push_back(std::log(x[own.at + j]) - std::log(x[own.at + own.size]));
      }
    }
    return std::all_of(u.begin(), u.end(), [](double v) { return std::isfinite(v); });
  }

  // The inverse, writing the state of the switches as well
  bool to_values(const Cell& cell, const Vec& u, Vec& x) const {
    for (std::size_t s = 0; s < switches_.size(); ++s) x[switch_at_[s]] = cell.state[s];
    std::size_t k = 0;
    for (std::size_t c : cell.active) {
      const Coordinate& own = coordinates_[c];
      if (own.chart == Chart::kSimplex) {
        double top = 0.0, total = 0.0;
        for (std::size_t j = 0; j < own.size; ++j) top = std::max(top, u[k + j]);
        for (std::size_t j = 0; j <= own.size; ++j) total += x[own.at + j] = std::exp((j < own.size ? u[k + j] : 0.0) - top);
        for (std::size_t j = 0; j <= own.size; ++j) if (!((x[own.at + j] /= total) > 0.0)) return false;
      } else {
        const double v = u[k];
        double value = v;
        if (own.chart == Chart::kLower) value = own.lower + std::exp(v);
        if (own.chart == Chart::kUpper) value = own.upper - std::exp(v);
        if (own.chart == Chart::kInterval) value = own.lower + (own.upper - own.lower)/(1.0 + std::exp(-v));
        if (!(value > own.lower && value < own.upper)) return false;
        x[own.at] = value;
      }
      k += own.size;
    }
    return true;
  }

  double jacobian(const Coordinate& own, const Vec& x) const {
    switch (own.chart) {
      case Chart::kReal: return 0.0;
      case Chart::kLower: return std::log(x[own.at] - own.lower);
      case Chart::kUpper: return std::log(own.upper - x[own.at]);
      case Chart::kInterval:
        return std::log(x[own.at] - own.lower) + std::log(own.upper - x[own.at]) - std::log(own.upper - own.lower);
      default: break;
    }
    double total = 0.0;
    for (std::size_t j = 0; j <= own.size; ++j) total += std::log(x[own.at + j]);
    return total;
  }

  // Mode and precision of the innovations given the globals. Start at the
  // Gaussian conditional, independent of the innovations in the chain.
  bool conditional(unsigned int chain, double loading, Vec& center, Vec& precision, bool& selected) const {
    const auto& c = *clusters_;
    const std::size_t groups = c.innovations.size();
    Vec mean, P;
    c.mean.read(chain, mean);
    c.precision.read(chain, P);
    Vec Q(groups, 1.0), b(groups);
    for (std::size_t i = 0; i < mean.size(); ++i) {
      Q[c.group[i]] += loading*loading*P[i];
      b[c.group[i]] += loading*P[i]*(c.y[i] - mean[i]);
    }
    center.resize(groups);
    for (std::size_t j = 0; j < groups; ++j) center[j] = b[j]/Q[j];
    precision = Q;
    const auto label = std::find(c.labels.begin(), c.labels.end(), c.branch.read_scalar(chain));
    selected = label != c.labels.end() && loading != 0.0;
    if (!selected) return true;

    Vec weight, score(groups), lower(groups, -inf), upper(groups, inf);
    c.weights[label - c.labels.begin()].read(chain, weight);
    // Five guarded Newton steps for the selected conditional, then curvature
    // at its center. Recompute the normalizing constant and its derivatives
    // each time, always starting with the original Gaussian quadratic.
    for (int step = 0; step <= 5; ++step) {
      precision = Q;
      for (std::size_t j = 0; j < groups; ++j) score[j] = b[j] - Q[j]*center[j];
      for (std::size_t i = 0; i < mean.size(); ++i) {
        const int j = c.group[i];
        const double mu = c.sign*(mean[i] + loading*center[j]), root = std::sqrt(P[i]);
        double mass = weight.back(), first = 0.0, second = 0.0;
        for (std::size_t k = 0; k < c.cuts.size(); ++k) {
          const double change = weight[k] - weight[k + 1];
          if (change == 0.0) continue;
          const double t = (mu - c.cuts[k]*c.se[i])*root;
          const double slope = change*0.3989422804014327*std::exp(-0.5*t*t);
          mass += change*0.5*std::erfc(-t/std::sqrt(2.0));
          first += slope;
          second -= t*slope;
        }
        if (!(mass > 0.0)) return false;
        const double change = c.sign*loading*root*first/mass;
        score[j] -= change;
        precision[j] += loading*loading*P[i]*second/mass - change*change;
      }
      if (step == 5) break;
      for (std::size_t j = 0; j < groups; ++j) {
        if (!(precision[j] > 0.0) || !std::isfinite(score[j])) return false;
        // The unit prior precision bounds the distance to the mode by |score|.
        const double z = center[j], edge = z + score[j];
        lower[j] = std::max(lower[j], std::min(z, edge));
        upper[j] = std::min(upper[j], std::max(z, edge));
        const double next = z + score[j]/precision[j];
        center[j] = next >= lower[j] && next <= upper[j] ? next : (lower[j] + upper[j])/2.0;
      }
    }
    return true;
  }

  // The sampling ratio uses the exact graph likelihood and the innovation
  // prior divided by this proposal. Setup alone uses the Laplace constant.
  enum class Use { Center, Current, Draw };
  double innovations(Vec& x, unsigned int chain, Use use, RNG* rng) const {
    const auto& c = *clusters_;
    Vec zero = x, center, precision;
    std::fill(zero.begin() + static_cast<std::ptrdiff_t>(first_innovation_), zero.end(), 0.0);
    view_->setValue(zero, chain);
    const double loading = c.loading.read_scalar(chain);
    bool selected = false;
    if (!conditional(chain, loading, center, precision, selected)) return -inf;

    // One mixture draw for the whole vector. Gaussian branches have an
    // exact normal conditional, so they do not need a heavy-tailed component.
    const bool mixture = selected && use != Use::Center;
    const bool heavy = mixture && use == Use::Draw && rng->uniform() < 0.1;
    constexpr double log_t8 = -0.9501086121502307;
    double normal = 0.0, student = 0.0;
    for (std::size_t j = 0; j < center.size(); ++j) {
      if (!(precision[j] > 0.0) || !std::isfinite(precision[j]) || !std::isfinite(center[j])) return -inf;
      double& z = x[first_innovation_ + j];
      if (use == Use::Draw) {
        double v = rng->normal();
        if (heavy) {
          double chi = 0.0;
          for (int k = 0; k < 8; ++k) {
            const double r = rng->normal();
            chi += r*r;
          }
          v *= std::sqrt(8.0/chi);
        }
        z = center[j] + v/std::sqrt(precision[j]);
      }
      if (use == Use::Center) z = center[j];
      const double e = z - center[j], square = precision[j]*e*e, scale = 0.5*std::log(precision[j]);
      normal += scale - 0.5*(log_2pi + square);
      if (mixture) student += scale + log_t8 - 4.5*std::log1p(square/8.0);
    }
    view_->setValue(x, chain);
    if (loading == 0.0) return 0.0;  // the proposal is the standard normal prior
    double correction = mixture ? -log_sum(std::log(0.9) + normal, std::log(0.1) + student) : -normal;
    for (const auto* z : c.innovations) correction += z->logDensity(chain, jags::PDF_FULL);
    return correction;
  }

  // Construct both endpoints from the same zero-innovation graph. A failed
  // reverse construction leaves the chain at its original state.
  Point endpoint(const Cell& cell, Vec& x, unsigned int chain, Use use, RNG* rng = nullptr) const {
    double correction = 0.0;
    if (clusters_) {
      correction = innovations(x, chain, use, rng);
      if (!std::isfinite(correction)) {
        if (use == Use::Current) view_->setValue(x, chain);
        return Point{};
      }
    } else if (use != Use::Current) view_->setValue(x, chain);
    Point out = evaluate(cell, x, chain);
    out.density += correction;
    return out;
  }

  // The graph must hold x
  Point evaluate(const Cell& cell, const Vec& x, unsigned int chain) const {
    Point point;
    double total = 0.0;
    for (const auto* node : switches_) total += node->logDensity(chain, jags::PDF_FULL);
    for (std::size_t c : cell.active) {
      const Coordinate& own = coordinates_[c];
      const double prior = own.node->logDensity(chain, jags::PDF_FULL) + jacobian(own, x);
      if (own.half()) point.prior.push_back(prior);
      total += prior;
    }
    for (const auto* child : view_->stochasticChildren()) total += child->logDensity(chain, jags::PDF_FULL);
    point.density = std::isnan(total) || total == inf ? -inf : total;
    return point;
  }

  double proposal(const Cell& cell, const Vec& u, const Vec& prior) const {
    const std::size_t p = u.size();
    if (!p) return 0.0;
    const double square = cell.fit.square(u);
    double total = log_sum(std::log(cell.half.empty() ? narrow_share + prior_share : narrow_share) - 0.5*square,
                           std::log(wide_share) - 0.125*square - static_cast<double>(p)*std::log(2.0)) + cell.fit.constant;
    if (!cell.half.empty()) {
      Vec rest(cell.rest.size());
      for (std::size_t j = 0; j < rest.size(); ++j) rest[j] = u[cell.rest[j]];
      total = log_sum(total, std::log(prior_share) + cell.others.constant - 0.5*cell.others.square(rest) +
                                 std::accumulate(prior.begin(), prior.end(), 0.0));
    }
    return total;
  }

  // Draws the unbounded coordinates of a cell. Draws from the prior leave the
  // graph with their values, which the caller replaces.
  Vec draw(const Cell& cell, unsigned int chain, RNG& rng) const {
    const double component = rng.uniform();
    if (cell.half.empty() || component >= prior_share) {
      const bool wide = component >= 1.0 - wide_share;
      return cell.fit.draw(wide ? 2.0 : 1.0, rng);
    }
    Vec u(cell.fit.p);
    const Vec rest = cell.others.draw(1.0, rng);
    for (std::size_t j = 0; j < rest.size(); ++j) u[cell.rest[j]] = rest[j];
    std::size_t k = 0;
    for (std::size_t c : cell.active) {
      const Coordinate& own = coordinates_[c];
      if (own.half()) {
        own.node->randomSample(&rng, chain);
        const double v = own.node->value(chain)[0];
        u[k] = std::log(own.chart == Chart::kLower ? v - own.lower : own.upper - v);
      }
      k += own.size;
    }
    return u;
  }

  // Newton steps with finite differences. The approximation is the one at the
  // last point where the step was computed.
  bool fit(Cell& cell, Vec x, Vec u, int iterations, unsigned int chain) const {
    const std::size_t p = u.size();
    Vec scale;
    for (std::size_t c : cell.active) scale.insert(scale.end(), coordinates_[c].size, coordinates_[c].scale);
    auto density = [&](const Vec& at) {
      if (!to_values(cell, at, x)) return -inf;
      return endpoint(cell, x, chain, Use::Center).density;
    };
    double current = density(u);
    if (current == -inf) return false;
    if (!p) {
      cell.log_weight = current;
      return true;
    }
    Vec gradient(p), H(p*p), h(p), at;
    for (int iteration = 0; iteration < iterations; ++iteration) {
      for (std::size_t i = 0; i < p; ++i) {
        h[i] = 1e-3*std::max(scale[i], 0.1*std::abs(u[i]));
        at = u;
        at[i] = u[i] + h[i];
        const double up = density(at);
        at[i] = u[i] - h[i];
        const double down = density(at);
        gradient[i] = (up - down)/(2.0*h[i]);
        H[i*p + i] = (2.0*current - up - down)/(h[i]*h[i]);
        for (std::size_t j = 0; j < i; ++j) {
          double cross = 0.0;
          for (const double a : {-1.0, 1.0}) for (const double b : {-1.0, 1.0}) {
            at[i] = u[i] + a*h[i];
            at[j] = u[j] + b*h[j];
            cross -= a*b*density(at);
          }
          at[j] = u[j];
          H[i*p + j] = H[j*p + i] = cross/(4.0*h[i]*h[j]);
        }
      }
      if (!std::all_of(H.begin(), H.end(), [](double v) { return std::isfinite(v); })) return false;
      Normal next;
      double penalty = 0.0;
      for (int attempt = 0;; ++attempt) {
        Vec Q = H;
        for (std::size_t i = 0; i < p; ++i) Q[i*p + i] += penalty*(std::abs(H[i*p + i]) + 1e-8);
        if (next.set(u, Q)) break;
        if (attempt == 15) return false;
        penalty = penalty == 0.0 ? 1e-3 : 5.0*penalty;
      }
      Vec step = gradient;
      solve_lower(next.factor, p, step);
      solve_upper(next.factor, p, step);
      double shrink = 1.0;
      for (std::size_t i = 0; i < p; ++i) shrink = std::max(shrink, std::abs(step[i])/(1.5*std::max(1.0, scale[i])));
      cell.fit = std::move(next);
      cell.log_weight = current - cell.fit.constant;
      bool improved = false;
      for (int half = 0; half < 9; ++half, shrink *= 2.0) {
        at = u;
        for (std::size_t i = 0; i < p; ++i) at[i] += step[i]/shrink;
        const double value = density(at);
        if (value > current) {
          improved = value - current > 1e-4;
          u = at;
          current = value;
          break;
        }
      }
      if (!improved) break;
    }
    return std::isfinite(cell.log_weight);
  }

  // The approximation of a state that takes location parameters out of the
  // model 'full': its normal law given that they are zero
  bool condition(Cell& cell, const Cell& full, Vec x, unsigned int chain) const {
    const std::size_t P = full.fit.p;
    std::vector<std::size_t> kept, closed;
    std::size_t k = 0;
    for (std::size_t c : full.active) {
      const bool stays = std::find(cell.active.begin(), cell.active.end(), c) != cell.active.end();
      for (std::size_t j = 0; j < coordinates_[c].size; ++j, ++k) (stays ? kept : closed).push_back(k);
    }
    Vec Q(P*P, 0.0);
    for (std::size_t i = 0; i < P; ++i) for (std::size_t j = 0; j < P; ++j) {
      for (std::size_t t = 0; t <= std::min(i, j); ++t) Q[i*P + j] += full.fit.factor[i*P + t]*full.fit.factor[j*P + t];
    }
    const std::size_t p = kept.size();
    Vec own(p*p), shift(p), mean(p);
    for (std::size_t i = 0; i < p; ++i) {
      for (std::size_t j = 0; j < p; ++j) own[i*p + j] = Q[kept[i]*P + kept[j]];
      for (std::size_t j : closed) shift[i] += Q[kept[i]*P + j]*full.fit.mean[j];
      mean[i] = full.fit.mean[kept[i]];
    }
    if (p) {
      if (!cell.fit.set(mean, own)) return false;
      solve_lower(cell.fit.factor, p, shift);
      solve_upper(cell.fit.factor, p, shift);
      for (std::size_t i = 0; i < p; ++i) cell.fit.mean[i] += shift[i];
    }
    if (!to_values(cell, cell.fit.mean, x)) return false;
    view_->setValue(x, chain);
    cell.log_weight = evaluate(cell, x, chain).density - cell.fit.constant;
    return std::isfinite(cell.log_weight);
  }

  // The law of the coordinates without one finite bound
  static bool set_others(Cell& cell) {
    if (cell.half.empty()) return true;
    const std::size_t p = cell.fit.p, r = cell.rest.size();
    Vec covariance(r*r), mean(r);
    for (std::size_t j = 0; j < r; ++j) {
      Vec column(p, 0.0);
      column[cell.rest[j]] = 1.0;
      solve_lower(cell.fit.factor, p, column);
      solve_upper(cell.fit.factor, p, column);
      for (std::size_t i = 0; i < r; ++i) covariance[i*r + j] = column[cell.rest[i]];
      mean[j] = cell.fit.mean[cell.rest[j]];
    }
    // The precision is the inverse of the covariance
    if (!cholesky(covariance, r)) return false;
    Vec precision(r*r);
    for (std::size_t j = 0; j < r; ++j) {
      Vec column(r, 0.0);
      column[j] = 1.0;
      solve_lower(covariance, r, column);
      solve_upper(covariance, r, column);
      for (std::size_t i = 0; i < r; ++i) precision[i*r + j] = column[i];
    }
    return cell.others.set(mean, precision);
  }

  void build(unsigned int chain) {
    built_ = true;
    const std::size_t S = switches_.size();
    // Switches that only take location parameters out of the model
    std::vector<std::size_t> linear, other;
    std::size_t fits = 1, cells = 1;
    for (std::size_t s = 0; s < S; ++s) {
      // Conditioning on a closed gate can miss a rare cluster configuration.
      // Count all its states toward max_fits, including location indicators.
      bool owns = false, plain = !clusters_ && first_level_[s] == 0 && levels_[s] == 2;
      for (const Coordinate& own : coordinates_) if (own.owner == static_cast<int>(s)) {
        owns = true;
        plain = plain && own.chart == Chart::kReal && own.levels == std::vector<int>{1};
      }
      (owns && plain ? linear : other).push_back(s);
      if (!(owns && plain)) fits *= static_cast<std::size_t>(levels_[s]);
      cells *= static_cast<std::size_t>(levels_[s]);
      if (fits > max_fits || cells > max_cells) return;
    }
    Vec saved(view_->length());
    view_->getValue(saved, chain);
    Vec start = saved;
    for (const Coordinate& own : coordinates_) {
      if (own.chart == Chart::kSimplex) std::fill_n(start.begin() + static_cast<std::ptrdiff_t>(own.at), own.size + 1, 1.0/static_cast<double>(own.size + 1));
      else start[own.at] = own.start;
    }
    auto attempt = [&](const std::function<bool()>& step) {
      try { return step(); } catch (const std::exception&) { return false; }
    };
    std::vector<char> refit;
    for (std::size_t f = 0; f < fits; ++f) {
      Cell full;
      full.state.assign(S, 1.0);
      std::size_t code = f;
      for (std::size_t s : other) {
        full.state[s] = first_level_[s] + static_cast<double>(code % static_cast<std::size_t>(levels_[s]));
        code /= static_cast<std::size_t>(levels_[s]);
      }
      activate(full);
      if (!attempt([&] { Vec u; return to_unbounded(full, start, u) && fit(full, start, u, 10, chain); })) continue;
      for (std::size_t closed = 1; closed < (std::size_t{1} << linear.size()); ++closed) {
        Cell cell;
        cell.state = full.state;
        for (std::size_t j = 0; j < linear.size(); ++j) if (closed >> j & 1U) cell.state[linear[j]] = 0.0;
        activate(cell);
        if (!attempt([&] { return condition(cell, full, start, chain); })) continue;
        cells_.push_back(std::move(cell));
        refit.push_back(1);
      }
      cells_.push_back(std::move(full));
      refit.push_back(0);
    }
    auto largest = [&] {
      double top = -inf;
      for (const Cell& cell : cells_) top = std::max(top, cell.log_weight);
      return top;
    };
    std::vector<std::size_t> order(cells_.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return cells_[a].log_weight > cells_[b].log_weight; });
    std::size_t refits = 0;
    const double top = largest();
    for (std::size_t j : order) {
      if (cells_[j].log_weight < top - refit_range || refits == max_refits) break;
      if (!refit[j] || !cells_[j].fit.p) continue;
      Cell better = cells_[j];
      ++refits;
      if (attempt([&] { return fit(better, start, better.fit.mean, 3, chain); })) cells_[j] = std::move(better);
    }
    view_->setValue(saved, chain);
    const double peak = largest();
    std::vector<Cell> kept;
    double sum = 0.0;
    for (Cell& cell : cells_) {
      // A flatter law of the cells protects against weights that are too low
      const double weight = 0.9*(cell.log_weight - peak);
      if (!(weight > -drop_range) || !set_others(cell)) continue;
      cell.log_weight = weight;
      cumulative_.push_back(sum += std::exp(weight));
      index_[cell.state] = kept.size();
      kept.push_back(std::move(cell));
    }
    cells_ = std::move(kept);
  }

public:
  ModeJumps(const JumpPlanData& plan, const jags::Graph& graph) : clusters_(plan.clusters) {
    std::vector<StochasticNode*> nodes;
    std::size_t at = 0;
    for (StochasticNode* node : plan.switches) {
      double lower = 0.0, upper = 0.0;
      if (node->length() != 1 || !node->isDiscreteValued()) throw std::runtime_error("A jump needs discrete scalar switches");
      node->support(&lower, &upper, 1, 0);
      if (!std::isfinite(lower) || !std::isfinite(upper) || upper - lower > 1000.0) throw std::runtime_error("A jump needs switches with few levels");
      switches_.push_back(node);
      switch_at_.push_back(at);
      first_level_.push_back(static_cast<int>(lower));
      levels_.push_back(static_cast<int>(upper - lower) + 1);
      nodes.push_back(node);
      ++at;
    }
    for (const JumpPlanData::Coordinate& declared : plan.coordinates) {
      Coordinate own;
      own.node = declared.node;
      own.at = at;
      own.owner = declared.owner;
      own.levels = declared.levels;
      const std::string& law = own.node->distribution()->name();
      if (own.node->isDiscreteValued()) throw std::runtime_error("A jump needs continuous parameters");
      if (own.node->length() > 1) {
        if (law != "ddirch") throw std::runtime_error("A jump needs scalar or Dirichlet parameters");
        own.chart = Chart::kSimplex;
        own.size = own.node->length() - 1;
      } else {
        own.node->support(&own.lower, &own.upper, 1, 0);
        const bool lower = std::isfinite(own.lower), upper = std::isfinite(own.upper);
        if (lower && upper) {
          own.chart = Chart::kInterval;
          own.start = 0.5*(own.lower + own.upper);
        } else if (lower || upper) {
          own.chart = lower ? Chart::kLower : Chart::kUpper;
          own.start = lower ? own.lower + 0.5*declared.scale : own.upper - 0.5*declared.scale;
        } else {
          own.scale = declared.scale;
          if (law == "dnorm" || law == "dt" || law == "dlogis" || law == "ddexp") own.start = own.node->parents()[0]->value(0)[0];
        }
        // Draws from the prior of the proposal must not depend on the state
        if (own.half()) for (const jags::Node* parent : own.node->parents()) usable_ = usable_ && parent->isFixed();
      }
      at += own.node->length();
      nodes.push_back(own.node);
      coordinates_.push_back(std::move(own));
    }
    if (clusters_) {
      first_innovation_ = at;
      std::set<StochasticNode*> seen(nodes.begin(), nodes.end());
      for (auto* z : clusters_->innovations) {
        if (!seen.insert(z).second || z->length() != 1 || jags::isBounded(z) || z->distribution()->name() != "dnorm" ||
            !z->parents()[0]->isFixed() || !z->parents()[1]->isFixed() ||
            z->parents()[0]->value(0)[0] != 0.0 || z->parents()[1]->value(0)[0] != 1.0)
          throw std::runtime_error("Clustered jumps need distinct standard normal innovations");
        nodes.push_back(z);
      }
      clusters_->mean.validate_informative(graph);
      clusters_->precision.validate_informative(graph);
      clusters_->loading.validate_informative(graph);
      clusters_->branch.validate_informative(graph);
      for (const auto& weight : clusters_->weights) weight.validate_informative(graph);
    }
    // Parameters that no estimate informs have other samplers
    for (StochasticNode* node : nodes) usable_ = usable_ && graph.contains(node);
    if (usable_) view_ = std::make_unique<GraphView>(nodes, graph, true);
    usable_ = usable_ && self_contained();
  }

  void update(unsigned int chain, RNG& rng) {
    if (!usable_) return;
    if (!built_) build(chain);
    if (cells_.empty()) return;
    Vec x(view_->length()), u;
    view_->getValue(x, chain);
    const auto here = index_.find(state_of(x));
    if (here == index_.end()) return;
    const Cell& from = cells_[here->second];
    if (!to_unbounded(from, x, u)) return;
    const Point current = endpoint(from, x, chain, Use::Current);
    if (current.density == -inf) return;
    const std::size_t chosen = static_cast<std::size_t>(
        std::lower_bound(cumulative_.begin(), cumulative_.end(), rng.uniform()*cumulative_.back()) - cumulative_.begin());
    const Cell& to = cells_[std::min(chosen, cells_.size() - 1)];
    Vec y = x;
    const Vec v = draw(to, chain, rng);
    bool accepted = false;
    if (to_values(to, v, y)) {
      const Point next = endpoint(to, y, chain, Use::Draw, &rng);
      const double ratio = next.density - current.density + from.log_weight + proposal(from, u, current.prior) -
                           to.log_weight - proposal(to, v, next.prior);
      accepted = std::log(rng.uniform()) < ratio;
    }
    if (!accepted) {
      view_->setValue(x, chain);
      return;
    }
    // The graph holds the new state of the switches, on which a prior can depend
    std::size_t next = 0;
    for (std::size_t c = 0; c < coordinates_.size(); ++c) {
      if (next < to.active.size() && to.active[next] == c) { ++next; continue; }
      const Coordinate& own = coordinates_[c];
      own.node->randomSample(&rng, chain);
      std::copy_n(own.node->value(chain), own.node->length(), y.begin() + static_cast<std::ptrdiff_t>(own.at));
    }
    view_->setValue(y, chain);
  }
};

class JumpFollowed final : public jags::Sampler {
  std::unique_ptr<jags::Sampler> first_;
  ModeJumps jumps_;

public:
  JumpFollowed(std::unique_ptr<jags::Sampler> first, const JumpPlanData& plan, const jags::Graph& graph)
      : Sampler(new GraphView(first->nodes(), graph, true)), first_(std::move(first)), jumps_(plan, graph) {}
  void update(unsigned int chain, RNG* rng) override {
    first_->update(chain, rng);
    jumps_.update(chain, *rng);
  }
  void adaptOff() override { first_->adaptOff(); }
  bool checkAdaptation() const override { return first_->checkAdaptation(); }
  bool isAdaptive() const override { return first_->isAdaptive(); }
  std::string name() const override { return first_->name(); }
};

}  // namespace

jags::Sampler* follow_with_mode_jumps(std::unique_ptr<jags::Sampler> first, const JumpPlanData& plan,
                                      const jags::Graph& graph) {
  return new JumpFollowed(std::move(first), plan, graph);
}

}  // namespace bt
