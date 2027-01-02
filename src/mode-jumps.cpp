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
#define R_NO_REMAP
#include "r_native_rng.h"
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
#include <span>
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
// Model and derivation in `Normal::set()`.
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

// Model and derivation in `Normal::set()`.
void solve_lower(const Vec& L, std::size_t p, Vec& x) {
  for (std::size_t i = 0; i < p; ++i) {
    for (std::size_t j = 0; j < i; ++j) x[i] -= L[i*p + j]*x[j];
    x[i] /= L[i*p + i];
  }
}

// Model and derivation in `Normal::set()`.
void solve_upper(const Vec& L, std::size_t p, Vec& x) {
  for (std::size_t i = p; i-- > 0;) {
    for (std::size_t j = i + 1; j < p; ++j) x[i] -= L[j*p + i]*x[j];
    x[i] /= L[i*p + i];
  }
}

// Model and derivation in `ModeJumps::proposal()`.
double log_sum(double a, double b) {
  const double top = std::max(a, b);
  return top == -inf ? -inf : top + std::log(std::exp(a - top) + std::exp(b - top));
}

// A normal law with the precision LL', or without precision a constant 1
struct Normal {
  std::size_t p = 0;
  Vec mean, factor;
  double constant = 0.0;

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Normal proposal with a precision factor
  //'
  //' Store the center, quadratic and normalizing constant together.
  //'
  //' @section Model and estimand of normal proposal with a precision factor:
  //' Given a cell, `precision` is \eqn{Q=LL^\top} and `mean` is \eqn{m}. At scale
  //' \eqn{s} the Gaussian proposal has covariance \eqn{s^2Q^{-1}}.
  //'
  //' @section Derivation:
  //' 1. `cholesky()` subtracts earlier row products before taking each diagonal
  //'    square root. A failed factorization refuses this approximation.
  //' 2. Store \eqn{\sum_j\log L_{jj}-p\log(2\pi)/2} as `constant`.
  //'    `Normal::square()` computes \eqn{\|L^\top(u-m)\|^2}.
  //' 3. `Normal::draw()` solves \eqn{L^\top(u-m)=s\,e} for independent standard
  //'    normals \eqn{e}. The log density subtracts \eqn{p\log s} and the quadratic
  //'    divided by \eqn{2s^2}.
  //'
  //' @section What must not change:
  //' Use the transpose in both the square and the solve. An empty vector has
  //' density one.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-generic-samplers.R` and
  //' `tests/testthat/test-clustered-jumps.R`
  //' @noRd
  bool set(Vec center, Vec precision) {
    p = center.size();
    mean = std::move(center);
    factor = std::move(precision);
    if (!cholesky(factor, p)) return false;
    constant = -0.5*log_2pi*static_cast<double>(p);
    for (std::size_t i = 0; i < p; ++i) constant += std::log(factor[i*p + i]);
    return std::isfinite(constant);
  }
  // Model and derivation in `Normal::set()`.
  double square(const Vec& u) const {
    double total = 0.0;
    for (std::size_t i = 0; i < p; ++i) {
      double v = 0.0;
      for (std::size_t j = i; j < p; ++j) v += factor[j*p + i]*(u[j] - mean[j]);
      total += v*v;
    }
    return total;
  }
  // Model and derivation in `Normal::set()`.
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
  double start = 0.0, scale = 1.0;    // graph start and unbounded step scale
  int owner = -1;                     // switch that takes it out of the model
  std::vector<int> levels;            // of this switch that keep it in

  bool half() const { return chart == Chart::kLower || chart == Chart::kUpper; }
};

struct Cell {
  Vec state;                          // of the switches
  std::vector<std::size_t> active;    // coordinates of the model
  std::vector<std::size_t> half;      // unbounded coordinates with one finite bound
  std::vector<std::size_t> rest;
  std::vector<Coordinate> local;      // if a switch enters a location or bounds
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
  std::vector<std::size_t> varying_;  // coordinates with a switch in their location or bounds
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
  // Model and derivation in `ModeJumps::self_contained()`.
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
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Closure of a jump proposal
  //'
  //' Check the graph before fitting a common proposal for the chains.
  //'
  //' @section Model and estimand of closure of a jump proposal:
  //' Given the switches, each active prior must factor independently. The
  //' likelihood must be determined by the declared coordinates, any cluster
  //' innovations and fixed values. Only active parameters can affect it.
  //'
  //' @section Derivation:
  //' 1. `sources()` follows deterministic parents to the first nonfixed stochastic
  //'    nodes. Allow only switches as sampled parents of the switches and
  //'    coordinate priors.
  //' 2. Add the coordinates and declared unit normals. Check every stochastic
  //'    child is fixed with all sources in this set.
  //' 3. Construction separately checks that one-sided prior proposals have fixed
  //'    parents. Use the other samplers when this factorization fails.
  //'
  //' @section What must not change:
  //' An omitted sampled parent could change a fitted proposal between chains. The
  //' caller must guarantee likelihood invariance for inactive coordinates.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-generic-samplers.R` and
  //' `tests/testthat/test-clustered-jumps.R`
  //' @noRd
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

  // The owner switch selects active coordinates. Separate the half-lines
  // for the prior component of the proposal.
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

  // The same interval must enter both transformations and the Jacobian.
  const Coordinate& coordinate(const Cell& cell, std::size_t c) const {
    return cell.local.empty() ? coordinates_[c] : cell.local[c];
  }

  // The unbounded coordinates of a cell from the values x, or false at the
  // edge of the support
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Unbounded coordinates of active parameters
  //'
  //' Transform from graph values to the space of the fitted normal.
  //'
  //' @section Model and estimand of unbounded coordinates of active parameters:
  //' Given the cell, `u` is an unconstrained chart of its active values `x`. For
  //' scalar bounds \eqn{a,b}, a single bound gives a log distance and two bounds
  //' give log odds. A simplex uses its last entry as the reference.
  //'
  //' @section Derivation:
  //' 1. Keep real values. Use \eqn{\log(x-a)}, \eqn{\log(b-x)} or
  //'    \eqn{\log((x-a)/(b-x))} for the three bounded cases.
  //' 2. On the simplex take \eqn{u_i=\log(x_i/x_k)} for \eqn{i<k}.
  //'    `ModeJumps::to_values()` appends zero and normalizes exponentials. Its
  //'    scalar inverses use signed exponentials or \eqn{x=a+(b-a)/(1+\exp(-u))}.
  //' 3. Use `ModeJumps::jacobian()` to express the target in this chart.
  //'
  //' @section What must not change:
  //' An unrepresentable chart leaves the current state intact. Do not shift the
  //' support or move an endpoint into the interior.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-generic-samplers.R` and
  //' `tests/testthat/test-clustered-jumps.R` and `maths/checks/jump-identities.py`
  //' @noRd
  bool to_unbounded(const Cell& cell, const Vec& x, Vec& u) const {
    u.clear();
    for (std::size_t c : cell.active) {
      const Coordinate& own = coordinate(cell, c);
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
  // Model and derivation in `ModeJumps::to_unbounded()`.
  bool to_values(const Cell& cell, const Vec& u, Vec& x) const {
    for (std::size_t s = 0; s < switches_.size(); ++s) x[switch_at_[s]] = cell.state[s];
    std::size_t k = 0;
    for (std::size_t c : cell.active) {
      const Coordinate& own = coordinate(cell, c);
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

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Jacobian of a jump coordinate
  //'
  //' Convert a prior density on graph values to one on the proposal coordinates.
  //'
  //' @section Model and estimand of jacobian of a jump coordinate:
  //' For a continuous coordinate \eqn{x=x(u)}, add \eqn{\log|\det(\partial
  //' x/\partial u)|} to its log density. Use the first \eqn{k-1} entries of a
  //' simplex as its free values.
  //'
  //' @section Derivation:
  //' 1. Differentiating the real and one-sided maps gives absolute derivatives one
  //'    and the distance from the finite bound.
  //' 2. On an interval the logistic derivative is \eqn{(x-a)(b-x)/(b-a)}.
  //' 3. On the simplex the derivative for the free entries \eqn{v} is
  //'    \eqn{\mathrm{diag}(v)-vv^\top}. Its determinant is \eqn{(1-\sum_i
  //'    v_i)\prod_i v_i=\prod_{i=1}^k x_i}.
  //'
  //' @section What must not change:
  //' Include the reference mass. The same change of variables applies to the prior
  //' component of the proposal.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-generic-samplers.R` and
  //' `tests/testthat/test-clustered-jumps.R` and `maths/checks/jump-identities.py`
  //' @noRd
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
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Conditional mode of a study innovation
  //'
  //' Build the working conditional for each group at fixed proposed global
  //' parameters.
  //'
  //' @section Model and estimand of conditional mode of a study innovation:
  //' Let \eqn{z_j\sim N(0,1)} independently. Given \eqn{z_j}, row \eqn{i} in group
  //' \eqn{j} has mean \eqn{m_i+a z_j} and precision `P`, where `mean` is read at
  //' zero innovations and \eqn{a} is `loading`. In a selected branch multiply the
  //' Gaussian density by the observed interval weight divided by the reporting
  //' probability.
  //'
  //' @section Derivation:
  //' 1. Completing the square gives `Q` and `b`. Start `center` at \eqn{b_j/Q_j}.
  //' \deqn{Q_j=1+a^2\sum_{i\in j}P_i,\qquad b_j=a\sum_{i\in j}P_i(y_i-m_i).}
  //' 2. For sign \eqn{d}, decreasing cuts \eqn{c_k}, standard errors \eqn{s_i} and
  //'    weights \eqn{w_k}, set \eqn{t_k=[d(m_i+a z_j)-c_ks_i]\sqrt{P_i}}. Sum
  //'    interval probabilities by differences \eqn{\Delta_k=w_k-w_{k+1}}. The
  //'    observed numerator is fixed as the innovation changes.
  //' \deqn{M_i=w_{\rm last}+\sum_k\Delta_k\Phi(t_k),\quad F_i=\sum_k\Delta_k\phi(t_k),\quad S_i=-\sum_k t_k\Delta_k\phi(t_k).}
  //' 3. `mass`, `first` and `second` are \eqn{M_i,F_i,S_i}. The first derivative
  //'    of \eqn{\log M_i} is `change` \eqn{D_i=da\sqrt{P_i}F_i/M_i}. Subtract it
  //'    in `score` and add the second derivative in the negative Hessian
  //'    `precision`.
  //' \deqn{g_j=b_j-Q_jz_j-\sum_{i\in j}D_i,\qquad H_j=Q_j+\sum_{i\in j}(a^2P_i S_i/M_i-D_i^2).}
  //' 4. The selected normal is an exponential family in its mean. Its negative log
  //'    curvature in the innovation is
  //'    \eqn{a^2P_i^2\mathrm{Var}(Y_i\mid\mathrm{reported})}. Including the prior
  //'    gives \eqn{H_j\ge1}, so the mode lies between `center` and `center` plus
  //'    `score`. Intersect these intervals and take five Newton steps, bisecting
  //'    if needed. Recompute the final curvature.
  //'
  //' @section What must not change:
  //' Use the sampling SE in the cutoff and the full working precision in the
  //' normal probability. Begin at zero innovations in both directions. The
  //' approximation only proposes a state.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-clustered-jumps.R` and `maths/checks/jump-identities.py`
  //' @noRd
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

public:
  // The sampling ratio uses the exact graph likelihood and the innovation
  // prior divided by this proposal. Setup alone uses the Laplace constant.
  enum class Use { Center, Current, Draw };
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Joint proposal of the study innovations
  //'
  //' Draw or score all innovations at one endpoint of the jump.
  //'
  //' @section Model and estimand of joint proposal of the study innovations:
  //' For fixed switches and globals, `ModeJumps::conditional()` gives center
  //' \eqn{m_j} and precision \eqn{H_j}. The target includes independent standard
  //' normal priors and the full graph likelihood. The proposal density is with
  //' respect to the unscaled innovations.
  //'
  //' @section Derivation:
  //' 1. `ModeJumps::innovations()` zeros the innovations before reading the graph. Use
  //'    \eqn{r_j=\sqrt{H_j}(z_j-m_j)}. The change of measure contributes
  //'    \eqn{\prod_j\sqrt{H_j}}.
  //' 2. In a selected branch with nonzero loading use one coin for the entire
  //'    vector. On the heavy branch divide each normal by an independent
  //'    \eqn{\sqrt{\chi^2_8/8}}. With
  //'    \eqn{t_8(r)=\Gamma(9/2)(1+r^2/8)^{-9/2}/(\sqrt{8\pi}\Gamma(4))}, the joint
  //'    density is
  //' \deqn{h(z)=\left(\prod_j\sqrt{H_j}\right)\left[0.9\prod_j\phi(r_j)+0.1\prod_j t_8(r_j)\right].}
  //' 3. `normal` and `student` include the log scale factors. For a Gaussian
  //'    branch use only `normal`. At zero loading the proposal is the prior and
  //'    the correction is zero.
  //' 4. `Draw` generates the proposed vector. `Current` scores the old vector as a
  //'    reverse draw. Both return \eqn{-\log h(z)}. `ModeJumps::innovations()`
  //'    then adds the innovation log priors \eqn{\sum_j\log\phi(z_j)}. Only
  //'    `Center` sets the vector to the mode and uses the Gaussian height for the
  //'    Laplace approximation.
  //'
  //' @section What must not change:
  //' Mix the products, with the same weights in the draw and density. Do not
  //' condition the proposal center on the current innovations.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-clustered-jumps.R` and `maths/checks/jump-identities.py`
  //' @noRd
  static double innovation_proposal(double* values, std::span<const double> center, std::span<const double> precision,
                                    bool selected, Use use, auto* rng) {
    // One mixture draw for the whole vector. Gaussian branches have an
    // exact normal conditional, so they do not need a heavy-tailed component.
    const bool mixture = selected && use != Use::Center;
    const bool heavy = mixture && use == Use::Draw && rng->uniform() < 0.1;
    constexpr double log_t8 = -0.9501086121502307;
    double normal = 0.0, student = 0.0;
    for (std::size_t j = 0; j < center.size(); ++j) {
      if (!(precision[j] > 0.0) || !std::isfinite(precision[j]) || !std::isfinite(center[j])) return -inf;
      double& z = values[j];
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
    return mixture ? -log_sum(std::log(0.9) + normal, std::log(0.1) + student) : -normal;
  }

private:
  // Model and derivation in `ModeJumps::innovation_proposal()`.
  double innovations(Vec& x, unsigned int chain, Use use, RNG* rng) const {
    const auto& c = *clusters_;
    Vec zero = x, center, precision;
    std::fill(zero.begin() + static_cast<std::ptrdiff_t>(first_innovation_), zero.end(), 0.0);
    view_->setValue(zero, chain);
    const double loading = c.loading.read_scalar(chain);
    bool selected = false;
    if (!conditional(chain, loading, center, precision, selected)) return -inf;

    double correction = innovation_proposal(x.data() + first_innovation_, center, precision, selected, use, rng);
    if (correction == -inf) return -inf;
    view_->setValue(x, chain);
    if (loading == 0.0) return 0.0;  // the proposal is the standard normal prior
    for (const auto* z : c.innovations) correction += z->logDensity(chain, jags::PDF_FULL);
    return correction;
  }

  // Construct both endpoints from the same zero-innovation graph. A failed
  // reverse construction leaves the chain at its original state.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Target corrected for a conditional proposal
  //'
  //' Evaluate the same endpoint function for the current and proposed states.
  //'
  //' @section Model and estimand of target corrected for a conditional proposal:
  //' For cell \eqn{c}, global coordinates \eqn{u} and innovations \eqn{z}, the
  //' sampling value is the log posterior density in these coordinates minus
  //' \eqn{\log h(z\mid c,u)} up to a common constant.
  //'
  //' @section Derivation:
  //' 1. `ModeJumps::innovations()` installs the endpoint and adds the log
  //'    innovation prior to the negative log density from
  //'    `ModeJumps::innovation_proposal()`. Omit both terms without innovations.
  //' 2. Add `ModeJumps::evaluate()` at that graph value. Only preparation
  //'    substitutes a Gaussian height at the center.
  //' 3. Refuse an unavailable endpoint. Restore the current state immediately if
  //'    its reverse construction failed. The caller restores a rejected draw.
  //'
  //' @section What must not change:
  //' Do not use the preparation approximation for acceptance. Each endpoint needs
  //' its own conditional law.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-generic-samplers.R` and
  //' `tests/testthat/test-clustered-jumps.R`
  //' @noRd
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
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Graph density of active jump parameters
  //'
  //' Evaluate the fitted factors at the installed endpoint.
  //'
  //' @section Model and estimand of graph density of active jump parameters:
  //' Given the installed innovations, the required factors are the switch
  //' probabilities, active priors and observed likelihood, in the unbounded
  //' coordinates. Dormant priors integrate to one.
  //'
  //' @section Derivation:
  //' 1. Sum the full log probabilities of every switch. For each active prior add
  //'    `ModeJumps::jacobian()` and save the transformed log prior for any half
  //'    line.
  //' 2. Add every stochastic child log density, including its normalization.
  //'    `ModeJumps::endpoint()` supplies the separate innovation terms.
  //'
  //' @section What must not change:
  //' Constants differing between cells matter even when the active dimensions
  //' differ.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-generic-samplers.R` and
  //' `tests/testthat/test-clustered-jumps.R` and `maths/checks/jump-identities.py`
  //' @noRd
  Point evaluate(const Cell& cell, const Vec& x, unsigned int chain) const {
    Point point;
    double total = 0.0;
    for (const auto* node : switches_) total += node->logDensity(chain, jags::PDF_FULL);
    for (std::size_t c : cell.active) {
      const Coordinate& own = coordinate(cell, c);
      const double prior = own.node->logDensity(chain, jags::PDF_FULL) + jacobian(own, x);
      if (own.half()) point.prior.push_back(prior);
      total += prior;
    }
    for (const auto* child : view_->stochasticChildren()) total += child->logDensity(chain, jags::PDF_FULL);
    point.density = std::isnan(total) || total == inf ? -inf : total;
    return point;
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Mixture density of global parameters
  //'
  //' Score a draw from the fitted cell law with all mixture components
  //' marginalized.
  //'
  //' @section Model and estimand of mixture density of global parameters:
  //' Let \eqn{N_s} denote the fitted normal on `u` in dimension \eqn{p} with SDs
  //' multiplied by \eqn{s}. For one-sided coordinates \eqn{H}, let \eqn{R} index
  //' the rest and \eqn{p_i^*} be transformed prior densities. The proposal within
  //' the cell is
  //' \deqn{q(u)=0.85N_1(u)+0.10N_2(u)+0.05N_{1,R}(u_R)\prod_{i\in H}p_i^*(u_i).}
  //'
  //' @section Derivation:
  //' 1. `ModeJumps::draw()` picks one component. The broad draw doubles a normal
  //'    deviation, so subtract \eqn{p\log 2} and divide `square` by eight in its
  //'    log density.
  //' 2. The prior component draws `half` in graph units and transforms them. Draw
  //'    `rest` independently from `ModeJumps::set_others()`. With no half lines,
  //'    add its weight to the narrow normal.
  //' 3. Combine all components by `log_sum()` for both endpoints. In dimension
  //'    zero return log density zero.
  //'
  //' @section What must not change:
  //' Use the marginal of the remaining coordinates, including correlations among
  //' them. Retain the Jacobian on the prior draw.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-generic-samplers.R` and
  //' `tests/testthat/test-clustered-jumps.R` and `maths/checks/jump-identities.py`
  //' @noRd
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
  // Model and derivation in `ModeJumps::proposal()`.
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
      const Coordinate& own = coordinate(cell, c);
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
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Normal approximation within a cell
  //'
  //' Prepare one independence proposal at deterministic starting values.
  //'
  //' @section Model and estimand of normal approximation within a cell:
  //' For fixed switches, let \eqn{f} be the log target on the active chart. With
  //' innovations use their Laplace integral, the joint density at the conditional
  //' center divided by the height of its normal approximation.
  //'
  //' @section Derivation:
  //' 1. Use central differences of `density` with widths `h` to estimate
  //'    `gradient` and negative Hessian `H`. A mixed entry uses four corners with
  //'    signs given by the product of offsets.
  //' 2. If necessary add a diagonal penalty to factor a positive precision. Solve
  //'    for the Newton step and shorten it until the score improves or the search
  //'    ends.
  //' 3. At the last factored point the integral of the centered quadratic
  //'    approximation is \eqn{\exp(f(u))(2\pi)^{p/2}|H|^{-1/2}} using the factored
  //'    precision. Thus `log_weight` is `current` minus `constant`. With no
  //'    coordinates the weight uses only the endpoint.
  //'
  //' @section What must not change:
  //' Penalties and iteration limits affect the proposal. They never enter the
  //' graph density.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-generic-samplers.R` and
  //' `tests/testthat/test-clustered-jumps.R`
  //' @noRd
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
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Conditional approximation for a closed gate
  //'
  //' Reuse an unclustered fit after removing ordinary location columns.
  //'
  //' @section Model and estimand of conditional approximation for a closed gate:
  //' Partition the fitted normal into kept coordinates \eqn{K} and closed
  //' coordinates \eqn{C}. The proposal starts from the law of the former given
  //' \eqn{u_C=0}.
  //'
  //' @section Derivation:
  //' 1. Recover precision \eqn{Q=LL^\top}. In the normal quadratic, fixing the
  //'    closed coordinates at zero gives precision \eqn{Q_{KK}} and mean
  //'    \eqn{m_K+Q_{KK}^{-1}Q_{KC}m_C}.
  //' 2. Solve for this `shift` and evaluate the actual reduced cell at the
  //'    resulting mean. Divide its density by the conditional normal height.
  //'
  //' @section What must not change:
  //' The positive shift comes from subtracting the closed mean. Clustered cells
  //' get separate fits.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-generic-samplers.R` and `maths/checks/jump-identities.py`
  //' @noRd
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
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Marginal approximation beside prior draws
  //'
  //' Remove the half-line coordinates from one normal proposal by integration.
  //'
  //' @section Model and estimand of marginal approximation beside prior draws:
  //' Given the cell fit with precision \eqn{Q}, `others` has the subvector mean
  //' and covariance \eqn{(Q^{-1})_{RR}} on `rest`.
  //'
  //' @section Derivation:
  //' 1. Solve against selected coordinate vectors to obtain the required columns
  //'    of \eqn{Q^{-1}}.
  //' 2. Restrict to `rest`, factor this covariance and solve once more for its
  //'    precision. Use the resulting normal in `ModeJumps::proposal()`.
  //'
  //' @section What must not change:
  //' Restrict the covariance before inverting it. Restricting the precision would
  //' condition on the omitted values.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-generic-samplers.R` and `maths/checks/jump-identities.py`
  //' @noRd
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

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Proposal probabilities of the cells
  //'
  //' Set a common, fixed distribution over configurations of the switches.
  //'
  //' @section Model and estimand of proposal probabilities of the cells:
  //' Each state of the switches is a cell. On the set of usable approximations
  //' with log integral estimates \eqn{\ell_c}, the proposal mass is proportional
  //' to \eqn{\exp(0.9(\ell_c-\max_k\ell_k))}.
  //'
  //' @section Derivation:
  //' 1. Count all cells. For unclustered binary gates controlling only real slabs,
  //'    start with the gate open. Count every clustered state separately.
  //'    Exceeding `max_cells` or `max_fits` leaves the jump idle.
  //' 2. Start a real coordinate at its prior location when the prior declares one,
  //'    otherwise at zero, and an interval at its midpoint. If a switch enters a
  //'    location or the bounds, install the switches of the cell before reading
  //'    them and retain the same interval for both directions of the jump.
  //'    These starts do not use the state of a chain. Fit each full cell with
  //'    `ModeJumps::fit()`. Obtain reduced fits by
  //'    `ModeJumps::condition()` and try refitting the most heavily weighted ones.
  //'    Restore the saved graph.
  //' 3. Drop unavailable approximations or those below the proposal weight cutoff.
  //'    Save `log_weight`, `index_` and unnormalized `cumulative_` for exactly the
  //'    same retained cells.
  //'
  //' @section What must not change:
  //' A cell outside the proposal keeps its ordinary updates, which then have to
  //' reach it. A jump there is the identity in both directions, so no weight
  //' threshold truncates the posterior.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-generic-samplers.R` and
  //' `tests/testthat/test-clustered-jumps.R`
  //' @noRd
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
    Vec start(saved.size());
    for (const Coordinate& own : coordinates_) {
      if (own.chart == Chart::kSimplex) std::fill_n(start.begin() + static_cast<std::ptrdiff_t>(own.at), own.size + 1, 1.0/static_cast<double>(own.size + 1));
      else start[own.at] = own.start;
    }
    auto attempt = [&](const std::function<bool()>& step) {
      try { return step(); } catch (const std::exception&) { return false; }
    };
    auto prepare_cell = [&](Cell& cell) {
      activate(cell);
      if (varying_.empty()) return true;
      for (std::size_t s = 0; s < S; ++s) start[switch_at_[s]] = cell.state[s];
      view_->setValue(start, chain);
      cell.local = coordinates_;
      for (std::size_t c : varying_) {
        Coordinate& own = cell.local[c];
        if (own.chart == Chart::kReal) {
          start[own.at] = own.node->parents()[0]->value(chain)[0];
          continue;
        }
        own.node->support(&own.lower, &own.upper, 1, chain);
        // A one-sided proposal requires fixed parents for its prior draw.
        if (!std::isfinite(own.lower) || !std::isfinite(own.upper)) return false;
        start[own.at] = 0.5*(own.lower + own.upper);
      }
      return true;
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
      if (!attempt([&] {
        Vec u;
        return prepare_cell(full) && to_unbounded(full, start, u) && fit(full, start, u, 10, chain);
      })) continue;
      for (std::size_t closed = 1; closed < (std::size_t{1} << linear.size()); ++closed) {
        Cell cell;
        cell.state = full.state;
        for (std::size_t j = 0; j < linear.size(); ++j) if (closed >> j & 1U) cell.state[linear[j]] = 0.0;
        if (!attempt([&] { return prepare_cell(cell) && condition(cell, full, start, chain); })) continue;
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
  // Model and derivation in `ModeJumps::self_contained()`.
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
      } else if (!jags::isSupportFixed(own.node)) {
        own.chart = Chart::kInterval;
        varying_.push_back(coordinates_.size());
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
          if (law == "dnorm" || law == "dt" || law == "dlogis" || law == "ddexp") {
            const auto* location = own.node->parents()[0];
            if (location->isFixed()) own.start = location->value(0)[0];
            else varying_.push_back(coordinates_.size());
          }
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

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Acceptance of a model jump
  //'
  //' Append an independence Metropolis step to the primary sampler.
  //'
  //' @section Model and estimand of acceptance of a model jump:
  //' Let \eqn{x=(c,u,z)} contain the switches, active unbounded coordinates and
  //' any study innovations. The target \eqn{\pi(x)} is the joint posterior with
  //' inactive parameters integrated out. Propose independently with \eqn{Q(x)=w_c
  //' q_c(u) h_c(z\mid u)} using the fixed cell law, global mixture and conditional
  //' study proposal.
  //'
  //' @section Derivation:
  //' 1. Locate the old cell `from`. If outside the proposal, stay. Evaluate the
  //'    reverse endpoint `current` at the actual old innovations. Choose `to` by
  //'    cumulative mass, draw its globals and evaluate `next` with a fresh
  //'    conditional draw.
  //' 2. `ModeJumps::endpoint()` returns \eqn{D(x)=\log\pi(x)-\log h_c(z\mid u)}
  //'    including the coordinate Jacobians. For proposed \eqn{y=(d,v,z')} use
  //' \deqn{\log r=D(y)-D(x)+\log w_c+\log q_c(u)-\log w_d-\log q_d(v).}
  //' 3. Accept when the log uniform is below `ratio`. Both flows equal
  //'    \eqn{\min(\pi(x)Q(y),\pi(y)Q(x))}. On rejection restore every old node.
  //' 4. After acceptance refresh all dormant parameters from their priors
  //'    conditional on the new switches. These normalized factors cancel in the
  //'    full ratio.
  //'
  //' @section What must not change:
  //' Use the old proposal in the numerator, including its study density. Keep the
  //' primary sampler for states outside the proposal.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-generic-samplers.R` and
  //' `tests/testthat/test-clustered-jumps.R` and `maths/checks/jump-identities.py`
  //' @noRd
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
  // Model and derivation in `ModeJumps::update()`.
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

// Model and derivation in `ModeJumps::update()`.
jags::Sampler* follow_with_mode_jumps(std::unique_ptr<jags::Sampler> first, const JumpPlanData& plan,
                                      const jags::Graph& graph) {
  return new JumpFollowed(std::move(first), plan, graph);
}

// Standalone draw and both log proposal densities, using the same kernel
// as `ModeJumps::innovations()` with R's random stream.
extern "C" SEXP bt_jump_innovations(SEXP center, SEXP precision) {
  const int n = Rf_length(center);
  if (Rf_length(precision) != n) Rf_error("Supply one precision per innovation.");
  SEXP out = PROTECT(Rf_allocVector(REALSXP, n + 2));
  const std::span<const double> m(REAL(center), n), H(REAL(precision), n);
  r::RNative rng;
  GetRNGstate();
  REAL(out)[n] = -ModeJumps::innovation_proposal(REAL(out), m, H, true, ModeJumps::Use::Draw, &rng);
  REAL(out)[n + 1] = -ModeJumps::innovation_proposal(REAL(out), m, H, true, ModeJumps::Use::Current, &rng);
  PutRNGstate();
  UNPROTECT(1);
  return out;
}

}  // namespace bt
