// Joint moves of random effects with standard normal innovations z. The
// effects of group g are u_g = s*(L_K z)_g L', with a constant factor L_K of the
// groups, a covariance factor L of the coefficients and a scale s. The data
// depend on the fixed effects b and on u through the linear predictor only.
// The first moves keep the predictor and all other parents of the data
// unchanged, so none evaluates the likelihood:
//  (1) fixed effects and their inclusion against the effects of one block,
//  (2) the variance of one block, given its effects and all other variances,
//  (3) correlations and variance shares inside a block, given its effects,
//  (4) the variances and the inclusion of two effects of the same groups, given
//      the sum of the two,
//  (5) the variances of two effects of other groups, given both effects up to
//      the shifts that leave their sum unchanged in the data,
//  (6) the variance of an effect that is out of the model, from its prior given
//      all other variances. It would follow them otherwise, and the effect could
//      not return with a variance that suits the data.
// The others use a normal working model of the data for their proposals, and
// the likelihood of the model to accept them:
//  (7) the inclusion of one of two effects of other groups,
//  (8) the variance and the inclusion of a component that is integrated out,
//      against the variance of a sampled effect.
#include "effect_moves.h"

#include <distribution/ScalarDist.h>
#include <graph/StochasticNode.h>
#include <sampler/GraphView.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>

namespace bt {
namespace {

using jags::GraphView;
using jags::RNG;
using jags::StochasticNode;
using Vec = std::vector<double>;
constexpr double inf = std::numeric_limits<double>::infinity();
// Shares closer to 0 or 1 lose the precision of the smaller variance.
constexpr double kShareFloor = 9.5367431640625e-7;  // 2^-20
constexpr double kPivotFloor = 1e-10;
constexpr double kLiftLimit = 1e8;

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Scalar prior factor in an effect move
//'
//' Evaluate the part of a prior that changes along the proposed direction.
//'
//' @section Model and estimand of scalar prior factor in an effect move:
//' Given its fixed parents, a continuous node contributes the log of its JAGS
//' prior at `value`, up to a constant independent of the change.
//'
//' @section Derivation:
//' 1. Read the support and distribution parameters for this chain.
//' 2. Outside the open interval return negative infinity. Inside, evaluate
//'    `PDF_PRIOR` with the declared bounds.
//'
//' @section What must not change:
//' Only drop terms constant in the move. A prior depending on another moving
//' parameter needs a joint evaluation.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
//' @noRd
double prior_density(const StochasticNode* node, double value, unsigned int chain) {
  const auto* law = dynamic_cast<const jags::ScalarDist*>(node->distribution());
  if (!law) throw std::runtime_error("Joint moves need parameters with scalar priors");
  double lower = 0.0, upper = 0.0;
  node->support(&lower, &upper, 1, chain);
  if (!(value > lower && value < upper)) return -inf;
  std::vector<const double*> parameters;
  for (unsigned long i = 0; i < law->npar(); ++i) parameters.push_back(node->parents()[i]->value(chain));
  return law->logDensity(value, jags::PDF_PRIOR, parameters, node->lowerLimit(chain), node->upperLimit(chain));
}

// Slice with a randomized limit on the steps out (Neal 2003). The width
// must not depend on the current value. The density at x is start.
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Slice update along one coordinate
//'
//' Draw a new point using a randomly positioned interval.
//'
//' @section Model and estimand of slice update along one coordinate:
//' For log density `density` on a line and current position `x`, augment with a
//' height uniform below the density. Conditional on the height the target is
//' uniform on the slice.
//'
//' @section Derivation:
//' 1. Subtract an exponential draw of mean one from the current log density
//'    `start` to obtain the log height.
//' 2. Place `x` uniformly in an interval of the chosen width. Split 31 possible
//'    expansions uniformly between the two ends and step out while the endpoints
//'    are in the slice.
//' 3. Draw uniformly in the bracket and shrink a rejected side towards `x`. An
//'    accepted point has the same bracket and shrink path probabilities in
//'    reverse. An invalid starting score or exhausted search leaves `x` unchanged.
//'
//' @section What must not change:
//' Reserve the old point while shrinking. Adapt widths only during adaptation.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
//' @noRd
double slice(const std::function<double(double)>& density, double x, double start, double width, RNG& rng) {
  if (!std::isfinite(start)) return x;
  const double height = start - rng.exponential();
  double lower = x - width * rng.uniform(), upper = lower + width;
  int left = static_cast<int>(32.0 * rng.uniform()), right = 31 - left;
  while (left-- > 0 && density(lower) > height) lower -= width;
  while (right-- > 0 && density(upper) > height) upper += width;
  for (int i = 0; i < 256; ++i) {
    const double y = lower + (upper - lower) * rng.uniform();
    if (density(y) >= height) return y;
    (y < x ? lower : upper) = y;
  }
  return x;
}

// Model and derivation in `slice()`.
double slice(const std::function<double(double)>& density, double x, double width, RNG& rng) {
  return slice(density, x, density(x), width, rng);
}

// The position of the variances holds only the size of the root, not its sign.
// Model and derivation in `tree_position()`.
void check_root(const StochasticNode* root, unsigned int nchain) {
  for (unsigned int chain = 0; chain < nchain; ++chain) {
    double lower = 0.0, upper = 0.0;
    root->support(&lower, &upper, 1, chain);
    if (!(lower >= 0.0)) throw std::runtime_error("The total of the variance components needs a prior on positive values");
  }
}

// The variances of all leaves at the root and the shares x
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Variances along a tree of shares
//'
//' Convert the total standard deviation and split fractions to component
//' variances.
//'
//' @section Model and estimand of variances along a tree of shares:
//' With nonnegative root `x[0]` and fractions \eqn{h_s}, the variance of leaf
//' \eqn{m} is the squared root times the product of its path factors.
//'
//' @section Derivation:
//' 1. Initialize `v` with the root squared.
//' 2. A positive entry of `paths` multiplies by \eqn{h_s}, a negative one by
//'    \eqn{1-h_s} and zero leaves the value unchanged. Each split therefore
//'    preserves its parent variance.
//'
//' @section What must not change:
//' The root is an SD. Keep dormant components in this transformation.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
//' @noRd
void leaf_variances(const VarianceTree& tree, const double* x, Vec& v) {
  v.assign(tree.leaves, x[0]*x[0]);
  for (std::size_t m = 0; m < tree.leaves; ++m) for (std::size_t s = 0; s < tree.shares.size(); ++s) {
    const int side = tree.paths[m + tree.leaves*s];
    if (side) v[m] *= side > 0 ? x[1 + s] : 1.0 - x[1 + s];
  }
}

// The root and the shares x at the variances v. Returns the logarithm of the
// Jacobian of this map, or -inf if a share is too close to 0 or 1.
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Inverse variance tree and its Jacobian
//'
//' Recover the original parameters and their volume element from component
//' variances.
//'
//' @section Model and estimand of inverse variance tree and its Jacobian:
//' For leaf variances `v` with total \eqn{T}, return the root SD and each
//' first-child share in `x`. Let \eqn{A_s} be the sum of variances below split
//' \eqn{s}.
//'
//' @section Derivation:
//' 1. Set `x[0]` to \eqn{\sqrt{T}}. Find `first` and `all` by the signs of each
//'    column of `paths` and divide.
//' 2. The map from child variances \eqn{a,b} to \eqn{(a+b,a/(a+b))} has absolute
//'    determinant \eqn{1/(a+b)}. The last square root contributes \eqn{1/(2\sqrt
//'    T)}.
//' 3. Drop the common factor one half. Return \eqn{-\log(T)/2-\sum_s\log A_s}. A
//'    log variance change additionally contributes its own log derivative.
//'
//' @section What must not change:
//' The share floor only disables this change of coordinates outside its working
//' region. The original updates must retain the full support.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
//' @noRd
double tree_position(const VarianceTree& tree, const Vec& v, Vec& x) {
  const double total = std::accumulate(v.begin(), v.end(), 0.0);
  if (!(total > 0.0) || !std::isfinite(total)) return -inf;
  x[0] = std::sqrt(total);
  double out = -0.5*std::log(total);
  for (std::size_t s = 0; s < tree.shares.size(); ++s) {
    double first = 0.0, all = 0.0;
    for (std::size_t m = 0; m < tree.leaves; ++m) if (const int side = tree.paths[m + tree.leaves*s]) {
      all += v[m];
      if (side > 0) first += v[m];
    }
    x[1 + s] = first/all;
    if (!(x[1 + s] >= kShareFloor && x[1 + s] <= 1.0 - kShareFloor)) return -inf;
    out -= std::log(all);
  }
  return out;
}

// A = s*L[o, ] of the coefficients o that occur in the data of a group, and
// the Cholesky factor C of AA'.
struct Loading {
  std::size_t p = 0;
  const std::vector<int>* o = nullptr;
  Vec A, C;
  double log_det = 0.0;

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Observed part of a random coefficient vector
  //'
  //' Build a factor for the coefficients visible in one group.
  //'
  //' @section Model and estimand of observed part of a random coefficient vector:
  //' For a unit normal vector \eqn{z} let \eqn{u=Az}, where `A` selects the
  //' observed rows of the scaled coefficient factor \eqn{sL}. Then \eqn{u\sim
  //' N(0,AA^\top)} before any fixed group transform.
  //'
  //' @section Derivation:
  //' 1. Select the rows `observed` and build `C` by factoring
  //'    \eqn{AA^\top=CC^\top}. Accumulate the log diagonal product in `log_det`.
  //' 2. `Loading::apply()` computes \eqn{Az}. `Loading::whiten()` solves for
  //'    \eqn{C^{-1}u}, a unit normal in the observed subspace.
  //'
  //' @section What must not change:
  //' Factor only visible coefficients. Refuse this move when a pivot is unusable,
  //' leaving the ordinary update available.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
  //' @noRd
  bool set(const std::vector<int>& observed, std::size_t size, double s, const Vec& L) {
    o = &observed;
    p = size;
    const std::size_t m = observed.size();
    A.assign(m*p, 0.0);
    C.assign(m*m, 0.0);
    log_det = 0.0;
    for (std::size_t a = 0; a < m; ++a) {
      const std::size_t row = observed[a];
      for (std::size_t k = 0; k <= row; ++k) A[a*p + k] = s*(L.empty() ? 1.0 : L[row*(row + 1)/2 + k]);
      for (std::size_t b = 0; b <= a; ++b) {
        double v = 0.0;
        for (std::size_t k = 0; k <= static_cast<std::size_t>(observed[b]); ++k) v += A[a*p + k]*A[b*p + k];
        const double full = v;
        for (std::size_t k = 0; k < b; ++k) v -= C[a*m + k]*C[b*m + k];
        if (a != b) {
          C[a*m + b] = v/C[b*m + b];
        } else {
          if (!(v > kPivotFloor*full) || !std::isfinite(v)) return false;
          C[a*m + a] = std::sqrt(v);
          log_det += 0.5*std::log(v);
        }
      }
    }
    return true;
  }
  // v = Az
  // Model and derivation in `Loading::set()`.
  void apply(const double* z, double* v) const {
    for (std::size_t a = 0; a < o->size(); ++a) {
      v[a] = 0.0;
      for (std::size_t k = 0; k <= static_cast<std::size_t>((*o)[a]); ++k) v[a] += A[a*p + k]*z[k];
    }
  }
  // v = C^-1 v
  // Model and derivation in `Loading::set()`.
  void whiten(double* v) const {
    const std::size_t m = o->size();
    for (std::size_t a = 0; a < m; ++a) {
      for (std::size_t k = 0; k < a; ++k) v[a] -= C[a*m + k]*v[k];
      v[a] /= C[a*m + a];
    }
  }
  // z += A'(AA')^-1 v, the shortest change of z that adds v to Az
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Minimum length change of an innovation
  //'
  //' Change the observed random coefficients by a specified amount.
  //'
  //' @section Model and estimand of minimum length change of an innovation:
  //' For full row rank `A` and desired change `v`, find the increment of least
  //' squared norm with \eqn{A\Delta z=v}.
  //'
  //' @section Derivation:
  //' 1. A minimizing vector is perpendicular to the null space, hence \eqn{\Delta
  //'    z=A^\top h}.
  //' 2. Solve \eqn{CC^\top h=v} using `Loading::whiten()` and back substitution,
  //'    then add \eqn{A^\top h} to `z`.
  //'
  //' @section What must not change:
  //' Leave the orthogonal complement unchanged. With a fresh normal start this is
  //' the conditional draw given the observed coefficients.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
  //' @noRd
  void lift(double* v, double* z) const {
    const std::size_t m = o->size();
    whiten(v);
    for (std::size_t a = m; a-- > 0;) {
      for (std::size_t k = a + 1; k < m; ++k) v[a] -= C[k*m + a]*v[k];
      v[a] /= C[a*m + a];
    }
    for (std::size_t a = 0; a < m; ++a) {
      for (std::size_t k = 0; k <= static_cast<std::size_t>((*o)[a]); ++k) z[k] += A[a*p + k]*v[a];
    }
  }
};

class EffectMoves {
  struct Trade {
    std::size_t block = 0;
    int leaf = 0;
    StochasticNode* gate = nullptr;
    bool free = false;
    std::unique_ptr<GraphView> view;
  };
  std::vector<Trade> trades_;
  std::vector<std::pair<std::size_t, int>> replacements_;  // pair and the side that switches
  std::vector<std::size_t> periods_;                       // of the replacements
  std::vector<Vec> trade_widths_;
  struct Views {
    std::unique_ptr<GraphView> effects, scale, covariance;
  };
  EffectPlanData plan_;
  std::vector<Views> views_;
  std::vector<std::vector<Vec>> widths_;  // chain, block, variance and covariance parameters
  std::vector<int> steps_;
  std::vector<std::vector<int>> checks_;  // chain, block, pair and then the variances
  std::vector<std::unique_ptr<GraphView>> pair_views_;
  std::unique_ptr<GraphView> tree_view_;
  std::vector<std::vector<std::array<double, 3>>> pair_widths_;  // chain, pair

  static void need_normal(const StochasticNode* node, bool standard) {
    const bool normal = node->length() == 1 && !jags::isBounded(node) && node->distribution()->name() == "dnorm" &&
        node->parents()[0]->isFixed() && node->parents()[1]->isFixed();
    if (!normal || (standard && (node->parents()[0]->value(0)[0] != 0.0 || node->parents()[1]->value(0)[0] != 1.0))) {
      throw std::runtime_error("Joint moves need unbounded normal effects and standard normal innovations");
    }
  }

  static void need_independent(const StochasticNode* gate) {
    if (gate->distribution()->name() != "dbern" || !gate->parents()[0]->isFixed()) {
      throw std::runtime_error("Joint moves need independent inclusion indicators");
    }
  }

  // Values of all varying parents of the data, by position: means together,
  // precisions together
  static std::vector<Vec> data_parents(const GraphView& view, unsigned int chain) {
    std::vector<Vec> out;
    for (const StochasticNode* child : view.stochasticChildren()) {
      const auto& parents = child->parents();
      if (out.size() < parents.size()) out.resize(parents.size());
      for (std::size_t k = 0; k < parents.size(); ++k) if (!parents[k]->isFixed()) {
        out[k].insert(out[k].end(), parents[k]->value(chain), parents[k]->value(chain) + parents[k]->length());
      }
    }
    return out;
  }
  // A declaration that does not match the graph would change the likelihood.
  static void check(const std::vector<Vec>& before, const GraphView& view, unsigned int chain) {
    const std::vector<Vec> after = data_parents(view, chain);
    for (std::size_t k = 0; k < after.size(); ++k) {
      double size = 0.0;
      for (double a : before[k]) if (std::isfinite(a)) size = std::max(size, std::abs(a));
      for (std::size_t i = 0; i < after[k].size(); ++i) {
        const double a = before[k][i], b = after[k][i];
        if (a == b || std::abs(b - a) <= 1e-4*size + 1e-12) continue;
        throw std::runtime_error("A joint move of random effects changed the likelihood. Its declaration does not match the model");
      }
    }
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Loading factors at the current scale
  //'
  //' Decide whether an inverse transformation is available for this block.
  //'
  //' @section Model and estimand of loading factors at the current scale:
  //' The contribution of a retained coefficient is a scalar loading `s` times a
  //' covariance factor and an independent normal innovation. At zero loading its
  //' innovation has no effect on the predictor.
  //'
  //' @section Derivation:
  //' 1. Read `loading` and any current lower triangular `factor`.
  //' 2. For a positive loading use `Loading::set()` for each group. Otherwise skip
  //'    the inverse move.
  //'
  //' @section What must not change:
  //' Never divide by a closed gate or replace a zero loading by a small positive
  //' one.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
  //' @noRd
  bool loadings(const EffectBlock& block, unsigned int chain, std::vector<Loading>& out) const {
    const double s = block.loading.read_scalar(chain);
    if (!(s > 0.0) || !std::isfinite(s)) return false;
    Vec L;
    if (!block.factor.empty()) block.factor.read(chain, L);
    out.resize(block.groups);
    for (std::size_t g = 0; g < block.groups; ++g) {
      if (!out[g].set(block.observed[g], block.size, s, L)) return false;
    }
    return true;
  }

  // The predictor is X_S (b + C d) + (the effects of z - H d), so d has a
  // normal distribution given the rest. A gate switches after its fixed
  // effects have moved into the random effects entirely (C is the identity).
  // The precision of d is H'H + C'PC. Its factor comes from an orthogonal
  // reduction of the stacked H and P^1/2 C, which can be nearly collinear.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Location coefficients given the predictor
  //'
  //' Update a linear combination of fixed effects and compensating random effects.
  //'
  //' @section Model and estimand of location coefficients given the predictor:
  //' Given the predictor and other parameters, the changing factors are the
  //' independent priors \eqn{\beta\sim N(m,P^{-1})}, \eqn{z\sim N(0,I)} and any
  //' inclusion probability. The design action of `C` equals the random action of
  //' `H` constructed by `Loading::lift()`.
  //'
  //' @section Derivation:
  //' 1. Move to \eqn{(\beta+Cd,z-Hd)}. At fixed directions this translation
  //'    preserves the predictor and has constant volume. For a whole gate first
  //'    absorb the included coefficients into `z`, so the reference has zero
  //'    contribution.
  //' 2. Stack `M` and `rhs` so the prior log kernel is
  //'    \eqn{-\|\mathrm{rhs}-Md\|^2/2}.
  //' \deqn{M=\begin{pmatrix}H\\P^{1/2}C\end{pmatrix},\qquad \mathrm{rhs}=\begin{pmatrix}z\\P^{1/2}(m-\beta)\end{pmatrix}.}
  //' 3. Orthogonalize the columns. For upper triangular factor `Q` and projected
  //'    right side `y`, draw \eqn{d=Q^{-1}(y+\epsilon)} with standard normal
  //'    noise.
  //' 4. For a whole gate, integrating the open slab adds \eqn{\|y\|^2/2-\log|\det
  //'    Q|+\log|\det P|/2-m^\top Pm/2} to the prior log odds. Draw the gate with
  //'    these odds. A closed gate refreshes its inactive slab from the prior.
  //'
  //' @section What must not change:
  //' Retain the prior mean terms. Never switch a partial direction as if it
  //' spanned the whole term.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
  //' @noRd
  void translate(const EffectBlock& block, const Views& own, const std::vector<Loading>& A, unsigned int chain,
                 RNG& rng) const {
    const std::size_t p = block.size, K = block.innovations.size(), J = plan_.coefficients.size();
    Vec x(J + K + plan_.gates.size()), v(p);
    own.effects->getValue(x, chain);
    double* z = &x[J];
    double* gates = &x[J + K];
    for (const EffectBlock::Unit& unit : block.units) {
      const std::size_t n = unit.columns.size(), r = unit.weights.size()/K;
      const bool was = unit.gate < 0 || gates[unit.gate] == 1.0;
      if (!was && !unit.whole) continue;
      Vec H(K*r), Q(r*r), y(r), beta(n), mean(n), precision(n);
      double largest = 0.0;
      for (std::size_t j = 0; j < r; ++j) for (std::size_t g = 0; g < block.groups; ++g) {
        const std::vector<int>& seen = block.observed[g];
        for (std::size_t a = 0; a < seen.size(); ++a) v[a] = unit.weights[g + block.groups*(seen[a] + p*j)];
        A[g].lift(v.data(), &H[j*K + g*p]);
      }
      for (double h : H) largest = std::max(largest, std::abs(h));
      // The random effects are too small to carry these fixed effects.
      if (!(largest < kLiftLimit)) continue;
      for (std::size_t i = 0; i < n; ++i) {
        const StochasticNode* node = plan_.coefficients[unit.columns[i]];
        beta[i] = x[unit.columns[i]];
        mean[i] = node->parents()[0]->value(chain)[0];
        precision[i] = node->parents()[1]->value(chain)[0];
      }
      if (unit.whole) {
        if (was) for (std::size_t j = 0; j < r; ++j) for (std::size_t k = 0; k < K; ++k) z[k] += H[j*K + k]*beta[j];
        std::fill(beta.begin(), beta.end(), 0.0);
      }
      const double* C = unit.combination.data();
      const std::size_t R = K + n;
      Vec M(R*r), rhs(z, z + K);
      for (std::size_t i = 0; i < n; ++i) rhs.push_back(std::sqrt(precision[i])*(mean[i] - beta[i]));
      for (std::size_t a = 0; a < r; ++a) {
        std::copy_n(&H[a*K], K, &M[a*R]);
        for (std::size_t i = 0; i < n; ++i) M[a*R + K + i] = std::sqrt(precision[i])*C[a*n + i];
      }
      double odds = 0.0;
      for (std::size_t a = 0; a < r; ++a) {
        double* q = &M[a*R];
        const double norm = std::sqrt(std::inner_product(q, q + R, q, 0.0));
        for (std::size_t k = 0; k < R; ++k) q[k] /= norm;
        Q[a*r + a] = norm;
        for (std::size_t b = a + 1; b < r; ++b) {
          double* other = &M[b*R];
          const double dot = std::inner_product(q, q + R, other, 0.0);
          for (std::size_t k = 0; k < R; ++k) other[k] -= dot*q[k];
          Q[b*r + a] = dot;
        }
        y[a] = std::inner_product(q, q + R, rhs.begin(), 0.0);
        for (std::size_t k = 0; k < R; ++k) rhs[k] -= y[a]*q[k];
        odds += 0.5*y[a]*y[a] - std::log(norm);
      }
      if (unit.whole) {
        for (std::size_t i = 0; i < n; ++i) odds += 0.5*std::log(precision[i]) - 0.5*precision[i]*mean[i]*mean[i];
        const double prior = plan_.gates[unit.gate]->parents()[0]->value(chain)[0];
        odds += std::log(prior) - std::log1p(-prior);
        const bool open = rng.uniform() < 1.0/(1.0 + std::exp(-odds));
        gates[unit.gate] = open;
        if (!open) {
          for (std::size_t i = 0; i < n; ++i) x[unit.columns[i]] = mean[i] + rng.normal()/std::sqrt(precision[i]);
          continue;
        }
      }
      for (std::size_t a = 0; a < r; ++a) y[a] += rng.normal();
      for (std::size_t a = r; a-- > 0;) {
        for (std::size_t k = a + 1; k < r; ++k) y[a] -= Q[k*r + a]*y[k];
        y[a] /= Q[a*r + a];
        for (std::size_t i = 0; i < n; ++i) beta[i] += C[a*n + i]*y[a];
        for (std::size_t k = 0; k < K; ++k) z[k] -= H[a*K + k]*y[a];
      }
      for (std::size_t i = 0; i < n; ++i) x[unit.columns[i]] = beta[i];
    }
    own.effects->setValue(x, chain);
  }

  // Coordinates: the logarithms of all variances v at the ends of the tree
  // of shares. Only the variance of this block changes.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Log variance at fixed realized effects
  //'
  //' Move one leaf while keeping its contribution and all other variances fixed.
  //'
  //' @section Model and estimand of log variance at fixed realized effects:
  //' Conditional on the realized visible effects, let `projected` be the
  //' projection of all innovations onto their observed row spaces. Their total
  //' dimension is `rank` and their squared norm is `length`.
  //'
  //' @section Derivation:
  //' 1. Apply each loading and lift the result from zero. For log variance
  //'    increment `step` \eqn{t}, scale only this projection by \eqn{e^{-t/2}} to
  //'    leave the effect fixed.
  //' 2. In addition to root and share log priors, `tree_position()` and the log
  //'    variance Jacobian \eqn{t}, include the innovation Jacobian and normal
  //'    kernel
  //' \deqn{-\mathrm{rank}\,t/2-\mathrm{length}\,\exp(-t)/2.}
  //' 3. Slice from zero and add `change` times the original projection. Components
  //'    outside the observed subspace keep their values.
  //'
  //' @section What must not change:
  //' Use the observed rank even when some groups do not use every coefficient. The
  //' data must see no changing parent.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
  //' @noRd
  void rescale(const EffectBlock& block, const Views& own, unsigned int chain, RNG& rng, double& width, bool adapt) const {
    const std::size_t S = plan_.scale.shares.size(), K = block.innovations.size(), p = block.size;
    std::vector<Loading> A;
    if (!loadings(block, chain, A)) return;
    Vec x(1 + S + K), v, projected(K), work(p);
    own.scale->getValue(x, chain);
    const double* z = &x[1 + S];
    leaf_variances(plan_.scale, x.data(), v);
    double length = 0.0;
    std::size_t rank = 0;
    for (std::size_t g = 0; g < block.groups; ++g) {
      A[g].apply(z + g*p, work.data());
      A[g].lift(work.data(), &projected[g*p]);
      rank += block.observed[g].size();
    }
    for (double value : projected) length += value*value;
    const double old = v[block.leaf];
    Vec y(1 + S);
    auto density = [&](double step) {
      v[block.leaf] = old*std::exp(step);
      if (!(v[block.leaf] > 0.0)) return -inf;
      double out = tree_position(plan_.scale, v, y);
      if (out == -inf) return -inf;
      out += step + prior_density(plan_.scale.root, y[0], chain);
      for (std::size_t s = 0; s < S; ++s) out += prior_density(plan_.scale.shares[s], y[1 + s], chain);
      out -= 0.5*static_cast<double>(rank)*step + 0.5*length*std::exp(-step);
      return std::isnan(out) ? -inf : out;
    };
    const double step = slice(density, 0.0, width, rng);
    if (step == 0.0) return;
    if (adapt) width += (std::max(3.0*std::abs(step), 1e-3) - width)/std::min(100, steps_[chain] + 5);
    density(step);
    std::copy(y.begin(), y.end(), x.begin());
    const double change = std::expm1(-0.5*step);
    for (std::size_t k = 0; k < K; ++k) x[1 + S + k] += change*projected[k];
    own.scale->setValue(x, chain);
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Covariance parameters at fixed effects
  //'
  //' Update covariance parameters after integrating unused innovation directions.
  //'
  //' @section Model and estimand of covariance parameters at fixed effects:
  //' At fixed observed effects `u` in a group, their distribution is normal with
  //' covariance \eqn{CC^\top} from `Loading::set()`. The graph likelihood remains
  //' constant.
  //'
  //' @section Derivation:
  //' 1. Compute `u` at the old loading. For each trial scalar parameter
  //'    reconstruct all factors.
  //' 2. Slice on the prior log density plus the sum of \eqn{-\log|\det
  //'    C|-\|C^{-1}u\|^2/2} over groups.
  //' 3. For each accepted factor start from a unit normal `z` and add the lift of
  //'    \eqn{u-Az}. This leaves an independent normal projection in the null
  //'    space. A square invertible factor needs no random start.
  //'
  //' @section What must not change:
  //' Use the determinant of the visible factor, and retain the unused uncertainty.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
  //' @noRd
  void covariance(const EffectBlock& block, const Views& own, unsigned int chain, RNG& rng, Vec& widths, bool adapt) const {
    const std::size_t T = block.covariance.size(), K = block.innovations.size(), p = block.size;
    std::vector<Loading> A;
    if (!T || !loadings(block, chain, A)) return;
    Vec x(T + K), u(K), work(p);
    own.covariance->getValue(x, chain);
    for (std::size_t g = 0; g < block.groups; ++g) A[g].apply(&x[T + g*p], &u[g*p]);
    for (std::size_t k = 0; k < (T > 1 ? 2*T : 1); ++k) {
      const std::size_t j = k % T;
      const double old = x[j];
      auto density = [&](double value) {
        double out = prior_density(block.covariance[j], value, chain);
        if (!std::isfinite(out)) return -inf;
        x[j] = value;
        try {
          own.covariance->setValue(x, chain);
        } catch (const std::domain_error&) {
          return -inf;
        }
        if (!loadings(block, chain, A)) return -inf;
        for (std::size_t g = 0; g < block.groups; ++g) {
          const std::size_t m = block.observed[g].size();
          std::copy_n(&u[g*p], m, work.begin());
          A[g].whiten(work.data());
          out -= A[g].log_det;
          for (std::size_t a = 0; a < m; ++a) out -= 0.5*work[a]*work[a];
        }
        return out;
      };
      const double value = slice(density, old, widths[1 + j], rng);
      if (adapt) widths[1 + j] += (std::max(3.0*std::abs(value - old), 1e-3) - widths[1 + j])/std::min(100, steps_[chain] + 5);
      x[j] = value;
      own.covariance->setValue(x, chain);
    }
    if (!loadings(block, chain, A)) throw std::runtime_error("Invalid covariance factor after a joint move");
    // Coordinates of the innovations that the data do not see are redrawn.
    for (std::size_t g = 0; g < block.groups; ++g) {
      const std::size_t m = block.observed[g].size();
      double* z = &x[T + g*p];
      for (std::size_t k = 0; k < p; ++k) z[k] = m < p ? rng.normal() : 0.0;
      A[g].apply(z, work.data());
      for (std::size_t a = 0; a < m; ++a) work[a] = u[g*p + a] - work[a];
      A[g].lift(work.data(), z);
    }
    own.covariance->setValue(x, chain);
  }

  // The state of a pair: root and shares, both innovations and the gates
  struct PairState {
    Vec x, v, y;
    double* z[2];
    double sd[2];
    bool in[2];
    std::size_t gate_at[2];
  };
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Paired component state
  //'
  //' Read the two latent blocks in the coordinates used by joint moves.
  //'
  //' @section Model and estimand of paired component state:
  //' For side \eqn{j}, leaf variance \eqn{v_j} and indicator \eqn{g_j}, the
  //' loading must be \eqn{g_j\sqrt{v_j}}. A side without a gate is always
  //' included.
  //'
  //' @section Derivation:
  //' 1. Recover both variances with `leaf_variances()` and locate the two
  //'    innovation vectors and optional gates.
  //' 2. Leave a pair with both loadings zero unchanged. Otherwise compare the
  //'    declared loadings with the gated SDs.
  //'
  //' @section What must not change:
  //' Do not infer the gate from a small variance. A mismatch invalidates the move.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
  //' @noRd
  bool read_pair(const EffectPair& pair, const GraphView& view, unsigned int chain, PairState& state) const {
    const std::size_t S = plan_.scale.shares.size();
    state.x.resize(view.length());
    state.y.resize(1 + S);
    view.getValue(state.x, chain);
    leaf_variances(plan_.scale, state.x.data(), state.v);
    state.z[0] = &state.x[1 + S];
    state.z[1] = state.z[0] + plan_.blocks[pair.blocks[0]].groups;
    std::size_t next = 1 + S + plan_.blocks[pair.blocks[0]].groups + plan_.blocks[pair.blocks[1]].groups;
    for (int side = 0; side < 2; ++side) {
      state.sd[side] = plan_.blocks[pair.blocks[side]].loading.read_scalar(chain);
      state.gate_at[side] = next;
      state.in[side] = !pair.gates[side] || state.x[next++] == 1.0;
    }
    if (!(state.sd[0] > 0.0) && !(state.sd[1] > 0.0)) return false;
    double error = 0.0;
    for (int side = 0; side < 2; ++side) {
      error += std::abs(state.sd[side] - state.in[side]*std::sqrt(state.v[plan_.blocks[pair.blocks[side]].leaf]));
    }
    if (error > 1e-6*(state.sd[0] + state.sd[1])) throw std::runtime_error("The variances of a joint move do not match the model");
    return true;
  }
  // Prior density of the logarithms of two variances, given all others. The
  // state holds these variances, and the root and the shares in y, afterwards.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Prior of two log variances
  //'
  //' Condition the tree law on all other leaf variances.
  //'
  //' @section Model and estimand of prior of two log variances:
  //' For coordinates `logs` \eqn{u_1,u_2} and unchanged other leaves, the prior in
  //' these coordinates is the root and share density times the inverse tree
  //' Jacobian and \eqn{\exp(u_1+u_2)}.
  //'
  //' @section Derivation:
  //' 1. Install both exponentials in `state.v`. Obtain `state.y` and the log
  //'    Jacobian with `tree_position()`.
  //' 2. Add both log variances and all affected original prior terms.
  //'
  //' @section What must not change:
  //' Changing one leaf can change several ancestor shares. Include them all.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
  //' @noRd
  double pair_prior(const EffectPair& pair, const double* logs, PairState& state, unsigned int chain) const {
    for (int side = 0; side < 2; ++side) state.v[plan_.blocks[pair.blocks[side]].leaf] = std::exp(logs[side]);
    double out = tree_position(plan_.scale, state.v, state.y);
    if (out == -inf) return -inf;
    out += logs[0] + logs[1] + prior_density(plan_.scale.root, state.y[0], chain);
    for (std::size_t s = 0; s < plan_.scale.shares.size(); ++s) out += prior_density(plan_.scale.shares[s], state.y[1 + s], chain);
    return out;
  }
  // Slices the logarithm of one variance, of the other, and the logit of the
  // first share of their sum
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Three slice directions for two log variances
  //'
  //' Alternate separate log variance changes with a change of allocation.
  //'
  //' @section Model and estimand of three slice directions for two log variances:
  //' The input density is with respect to the two log variances \eqn{x,y}. For
  //' their total and allocation use \eqn{t=\log(e^x+e^y)} and \eqn{d=x-y}.
  //'
  //' @section Derivation:
  //' 1. Slice each log variance holding the other fixed.
  //' 2. At fixed `total` change `logit` by a scalar step. Invert with
  //'    \eqn{x=t-\log(1+e^{-d})} and \eqn{y=t-\log(1+e^d)}. The determinant from
  //'    \eqn{(t,d)} to \eqn{(x,y)} is minus one.
  //' 3. Save the new log density after each move for the next slice.
  //'
  //' @section What must not change:
  //' No second allocation Jacobian is needed in log variance coordinates.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
  //' @noRd
  void slice_pair(const std::function<double(const double*)>& density, double* at, double& current, std::array<double, 3>& widths,
                  bool adapt, unsigned int chain, RNG& rng) const {
    for (int direction = 0; direction < 3; ++direction) {
      double to[2];
      auto target = [&](double step) {
        if (direction < 2) {
          to[0] = at[0] + (direction == 0)*step;
          to[1] = at[1] + (direction == 1)*step;
        } else {
          const double total = std::log(std::exp(at[0]) + std::exp(at[1])), logit = at[0] - at[1] + step;
          to[0] = total - std::log1p(std::exp(-logit));
          to[1] = total - std::log1p(std::exp(logit));
        }
        const double out = density(to);
        return std::isnan(out) ? -inf : out;
      };
      const double step = slice(target, 0.0, current, widths[direction], rng);
      if (step == 0.0) continue;
      if (adapt) widths[direction] += (std::max(3.0*std::abs(step), 1e-3) - widths[direction])/std::min(100, 3*steps_[chain] + 5);
      current = target(step);
      std::copy(to, to + 2, at);
    }
  }
  // out = M x or M'x, or adds sign*M x to out
  // Portable vectors of two doubles, about four times faster than a plain loop
  // Model and derivation in `EffectMoves::transfer()`.
  static double dot(const double* a, const double* b, std::size_t n) {
    typedef double Pair __attribute__((vector_size(16)));
    Pair sum[4] = {};
    std::size_t i = 0;
    for (; i + 8 <= n; i += 8) {
      Pair x[4], y[4];
      std::memcpy(x, a + i, sizeof x);
      std::memcpy(y, b + i, sizeof y);
      for (int k = 0; k < 4; ++k) sum[k] += x[k]*y[k];
    }
    const Pair all = (sum[0] + sum[1]) + (sum[2] + sum[3]);
    double out = all[0] + all[1];
    for (; i < n; ++i) out += a[i]*b[i];
    return out;
  }
  // Model and derivation in `EffectMoves::transfer()`.
  static void multiply(const Vec& M, std::size_t rows, const double* x, double* out, double sign) {
    for (std::size_t j = 0; j < M.size()/rows; ++j) for (std::size_t i = 0; i < rows; ++i) out[i] += sign*M[j*rows + i]*x[j];
  }
  // Model and derivation in `EffectMoves::transfer()`.
  static void project(const Vec& M, std::size_t rows, const double* x, double* out) {
    for (std::size_t j = 0; j < M.size()/rows; ++j) out[j] = dot(x, &M[j*rows], rows);
  }

  // Given the sum s of the two effects of every independent pair, the data do
  // not depend on their variances v and gates, and s has the variance
  // D = v1 + v2*size^2 of the effects that are in the model. A gate switches
  // along a line that keeps the total of the included variances and v1/v2, or
  // exchanges v1 and v2. These maps are linear in the logarithms of v with
  // determinant 1 or -1.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Exchange of effects on the same groups
  //'
  //' Move two variances and gates conditional on the sum of the effects.
  //'
  //' @section Model and estimand of exchange of effects on the same groups:
  //' After orthogonal projection the two independent standard normals
  //' \eqn{a_i,c_i} contribute `s` \eqn{s_i=r a_i+t_i c_i}, with the first included
  //' SD \eqn{r} and the second multiplied by `size` to give \eqn{t_i}. Hence
  //' \eqn{s_i\sim N(0,D_i)} for \eqn{D_i=r^2+t_i^2}.
  //'
  //' @section Derivation:
  //' 1. Add gate log odds and \eqn{-\sum_i(\log D_i+s_i^2/D_i)/2} to
  //'    `EffectMoves::pair_prior()`. Slice the variances at fixed gates.
  //' 2. Choose uniformly among other admissible nonempty gate settings. A swap
  //'    exchanges log variances. A single toggle shifts both by the old minus new
  //'    log included fraction, preserving their difference. The inverse uses the
  //'    opposite shift. Both absolute determinants are one and the available
  //'    counts agree.
  //' 3. Accept by the difference of these log densities. Given the retained sum
  //'    draw \eqn{e_i\sim N(0,1/D_i)} and set
  //' \deqn{a_i=r s_i/D_i+t_i e_i,\qquad c_i=t_i s_i/D_i-r e_i.}
  //' 4. Rotate both vectors back. An inactive side has its prior.
  //'
  //' @section What must not change:
  //' The fixed sum must still reproduce the same predictor. Hold gates reserved
  //' for readout.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
  //' @noRd
  void exchange(const EffectPair& pair, const GraphView& view, unsigned int chain, RNG& rng, std::array<double, 3>& widths,
                bool adapt) const {
    PairState state;
    if (!read_pair(pair, view, chain, state)) return;
    const std::size_t G = pair.size.size();
    bool* in = state.in;
    Vec a(G), c(G), s(G);
    project(pair.left, G, state.z[0], a.data());
    project(pair.right, G, state.z[1], c.data());
    double largest = 0.0;
    for (double d : pair.size) largest = std::max(largest, d*d);
    for (std::size_t i = 0; i < G; ++i) s[i] = state.sd[0]*a[i] + state.sd[1]*pair.size[i]*c[i];
    double odds[2] = {0.0, 0.0};
    for (int side = 0; side < 2; ++side) if (pair.gates[side]) {
      const double prior = pair.gates[side]->parents()[0]->value(chain)[0];
      odds[side] = std::log(prior) - std::log1p(-prior);
    }
    auto density = [&](const double* logs, const bool* set) {
      double out = pair_prior(pair, logs, state, chain);
      if (out == -inf) return -inf;
      const double r = set[0]*std::exp(logs[0]), t = set[1]*std::exp(logs[1]), unit = r + t*largest;
      double product = 1.0, sum = static_cast<double>(G)*std::log(unit), squares = 0.0;
      for (std::size_t i = 0; i < G; ++i) {
        const double D = r + t*pair.size[i]*pair.size[i];
        product *= D/unit;
        squares += s[i]*s[i]/D;
        // No factor is below 1e-12.
        if (i % 16 == 15 || i + 1 == G) {
          sum += std::log(product);
          product = 1.0;
        }
      }
      out += set[0]*odds[0] + set[1]*odds[1] - 0.5*(sum + squares);
      return std::isnan(out) ? -inf : out;
    };
    double at[2], to[2];
    for (int side = 0; side < 2; ++side) at[side] = std::log(state.v[plan_.blocks[pair.blocks[side]].leaf]);
    double current = density(at, in);
    if (!std::isfinite(current)) return;
    for (int round = 0; round < 3; ++round) {
      slice_pair([&](const double* logs) { return density(logs, in); }, at, current, widths, adapt, chain, rng);
      // One of the other sets of effects, but never none
      bool sets[2][2];
      int count = 0;
      for (int k = 1; k < 4; ++k) {
        const bool open = k & 1, other = k & 2;
        if ((open == in[0] && other == in[1]) || (open != in[0] && !pair.free[0]) || (other != in[1] && !pair.free[1])) continue;
        sets[count][0] = open;
        sets[count++][1] = other;
      }
      if (!count) continue;
      const bool* chosen = sets[count > 1 && rng.uniform() < 0.5];
      const double total = std::log(std::exp(at[0]) + std::exp(at[1]));
      auto share = [&](const bool* set) {  // logarithm of the included part of the total
        return set[0] && set[1] ? 0.0 : (set[0] ? at[0] : at[1]) - total;
      };
      if (chosen[0] != in[0] && chosen[1] != in[1]) {
        to[0] = at[1];
        to[1] = at[0];
      } else {
        const double shift = share(in) - share(chosen);
        to[0] = at[0] + shift;
        to[1] = at[1] + shift;
      }
      const double proposed = density(to, chosen);
      if (std::log(rng.uniform()) < proposed - current) {
        std::copy(to, to + 2, at);
        std::copy(chosen, chosen + 2, in);
        current = proposed;
      }
    }
    density(at, in);
    std::copy(state.y.begin(), state.y.end(), state.x.begin());
    // The two effects given their sum. One that is not in the model has its prior.
    for (std::size_t i = 0; i < G; ++i) {
      const double r = in[0]*std::exp(0.5*at[0]), t = in[1]*std::exp(0.5*at[1])*pair.size[i];
      const double D = r*r + t*t, e = rng.normal()/std::sqrt(D), mean = s[i]/D;
      a[i] = r*mean + t*e;
      c[i] = t*mean - r*e;
    }
    std::fill(state.z[0], state.z[0] + 2*G, 0.0);
    multiply(pair.left, G, a.data(), state.z[0], 1.0);
    multiply(pair.right, G, c.data(), state.z[1], 1.0);
    for (int side = 0; side < 2; ++side) if (pair.gates[side]) state.x[state.gate_at[side]] = in[side];
    view.setValue(state.x, chain);
  }

  // The shifts d of r*z + U*d and s*w - V*d are independent with the precisions
  // 1/v1 + size/v2, and are integrated out while the variances move.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Variance transfer between different groupings
  //'
  //' Integrate common directions of two included blocks.
  //'
  //' @section Model and estimand of variance transfer between different groupings:
  //' Write the scaled innovations as \eqn{a,c}. Their likelihood is invariant to
  //' \eqn{a+Ud,c-Vd}, where `left` and `right` have orthogonal columns with
  //' squared norms one and `size` respectively. Both effects must be active.
  //'
  //' @section Derivation:
  //' 1. At precisions \eqn{r,t}, expand the independent normal quadratics along a
  //'    shift. With `p` equal to \eqn{U^\top a} and `q` equal to \eqn{V^\top c},
  //'    obtain `precision` \eqn{H_i=r+t\,\mathrm{size}_i} and `linear` \eqn{l_i=t
  //'    q_i-r p_i}.
  //' 2. Add the scaled normal log densities and \eqn{\sum_i(l_i^2/H_i-\log H_i)/2}
  //'    from integrating out each shift to `EffectMoves::pair_prior()`. Slice both
  //'    log variances.
  //' 3. Draw independent \eqn{d_i\sim N(l_i/H_i,1/H_i)}, add and subtract the
  //'    corresponding shifts and divide each block by its new SD.
  //'
  //' @section What must not change:
  //' The dimension terms in the scaled normal densities depend on both group
  //' counts. The two shift signs are opposite.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
  //' @noRd
  void transfer(const EffectPair& pair, const GraphView& view, unsigned int chain, RNG& rng, std::array<double, 3>& widths,
                bool adapt) const {
    PairState state;
    if (!read_pair(pair, view, chain, state) || !state.in[0] || !state.in[1]) return;
    const std::size_t n = pair.size.size();
    const std::size_t G[2] = {plan_.blocks[pair.blocks[0]].groups, plan_.blocks[pair.blocks[1]].groups};
    double squares[2] = {0.0, 0.0};
    for (int side = 0; side < 2; ++side) for (std::size_t g = 0; g < G[side]; ++g) {
      state.z[side][g] *= state.sd[side];
      squares[side] += state.z[side][g]*state.z[side][g];
    }
    Vec p(n), q(n);
    project(pair.left, G[0], state.z[0], p.data());
    project(pair.right, G[1], state.z[1], q.data());
    auto density = [&](const double* logs) {
      double out = pair_prior(pair, logs, state, chain);
      if (out == -inf) return -inf;
      const double r = std::exp(-logs[0]), t = std::exp(-logs[1]);
      out -= 0.5*(static_cast<double>(G[0])*logs[0] + static_cast<double>(G[1])*logs[1] + r*squares[0] + t*squares[1]);
      for (std::size_t i = 0; i < n; ++i) {
        const double precision = r + t*pair.size[i], linear = t*q[i] - r*p[i];
        out += 0.5*(linear*linear/precision - std::log(precision));
      }
      return out;
    };
    double at[2];
    for (int side = 0; side < 2; ++side) at[side] = std::log(state.v[plan_.blocks[pair.blocks[side]].leaf]);
    double current = density(at);
    if (!std::isfinite(current)) return;
    slice_pair(density, at, current, widths, adapt, chain, rng);
    pair_prior(pair, at, state, chain);
    std::copy(state.y.begin(), state.y.end(), state.x.begin());
    const double r = std::exp(-at[0]), t = std::exp(-at[1]);
    for (std::size_t i = 0; i < n; ++i) {
      const double precision = r + t*pair.size[i];
      p[i] = (t*q[i] - r*p[i])/precision + rng.normal()/std::sqrt(precision);
    }
    multiply(pair.left, G[0], p.data(), state.z[0], 1.0);
    multiply(pair.right, G[1], p.data(), state.z[1], -1.0);
    for (int side = 0; side < 2; ++side) for (std::size_t g = 0; g < G[side]; ++g) state.z[side][g] *= std::exp(-0.5*at[side]);
    view.setValue(state.x, chain);
  }

  // Model and derivation in `EffectMoves::replace()`.
  double log_odds(const StochasticNode* gate, unsigned int chain) const {
    const double prior = gate->parents()[0]->value(chain)[0];
    return std::log(prior) - std::log1p(-prior);
  }
  // Residuals and precisions of the estimates in the working model
  // Model and derivation in `EffectMoves::trade()`.
  void read_working(unsigned int chain, Vec& e, Vec& p) const {
    plan_.mean.read(chain, e);
    plan_.precision.read(chain, p);
    for (std::size_t i = 0; i < e.size(); ++i) e[i] = plan_.y[i] - e[i];
  }

  // The innovations c of an effect that no shift of its pair reaches, given the
  // precisions P and the weighted residuals E of its groups in the working
  // model: their log density, or a draw of them.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Proposal for directions outside a shared effect
  //'
  //' Draw or score the orthogonal remainder for an inclusion change.
  //'
  //' @section Model and estimand of proposal for directions outside a shared effect:
  //' Given the working residuals without the proposed block, `P` collects group
  //' precisions and `E` weighted residual products. The proposal is the working
  //' Gaussian posterior of the component orthogonal to the common shifts. Its
  //' prior variance is \eqn{v=\exp(\mathrm{log\_variance})}.
  //'
  //' @section Derivation:
  //' 1. With diagonal group factors \eqn{f_h} the unconstrained normals have
  //'    precision \eqn{D_h=P_hf_h^2+1/v} and mean \eqn{m_h=E_h f_h/D_h}. For each
  //'    set condition on \eqn{l^\top c=0}, where \eqn{l} is `along`.
  //' 2. Subtract \eqn{D^{-1}l(l^\top c)/(l^\top D^{-1}l)} from a fresh draw. To
  //'    score, project the old value orthogonally. Divide by the density of the
  //'    normalized projection at zero, adding
  //'    \eqn{[\log(\mathrm{spread}/\mathrm{square})+\mathrm{at}^2/\mathrm{spread}]/2}
  //'    with `spread` equal to \eqn{l^\top D^{-1}l}, `square` to \eqn{l^\top l}
  //'    and `at` to \eqn{l^\top m}.
  //' 3. For a supplied orthonormal basis with effect matrix \eqn{F}, use
  //'    \eqn{CC^\top=F^\top\mathrm{diag}(P)F+I/v} and \eqn{m=C^{-1}F^\top E}. Draw
  //'    or score `b` through \eqn{C^\top b-m}, including \eqn{\log|\det C|}.
  //'    Restore the vector in the original basis.
  //'
  //' @section What must not change:
  //' Use the same subspace measure in both directions. Omit only the normal
  //' constants that cancel against the additional prior coordinates.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
  //' @noRd
  static double remainder(const EffectPair::Rest& rest, const EffectBlock& block, std::size_t sets, double log_variance,
                          const Vec& P, const Vec& E, bool draw, Vec& c, RNG& rng) {
    const std::size_t H = block.groups;
    const double inverse = std::exp(-log_variance);
    double out = 0.0;
    if (!rest.along.empty()) {
      // Independent normal values, given that they are orthogonal to 'along'
      Vec precision(H), mean(H), square(sets, 0.0), spread(sets, 0.0), at(sets, 0.0), value(sets, 0.0);
      for (std::size_t h = 0; h < H; ++h) {
        const double f = block.group_factor[h], m = rest.along[h];
        const int s = rest.set[h];
        precision[h] = P[h]*f*f + inverse;
        mean[h] = E[h]*f/precision[h];
        square[s] += m*m;
        spread[s] += m*m/precision[h];
        at[s] += m*mean[h];
        if (draw) c[h] = mean[h] + rng.normal()/std::sqrt(precision[h]);
        value[s] += m*c[h];
      }
      for (std::size_t h = 0; h < H; ++h) {
        const int s = rest.set[h];
        c[h] -= draw ? rest.along[h]/precision[h]*value[s]/spread[s] : rest.along[h]*value[s]/square[s];
        out += 0.5*std::log(precision[h]) - 0.5*precision[h]*(c[h] - mean[h])*(c[h] - mean[h]);
      }
      for (std::size_t s = 0; s < sets; ++s) out += 0.5*std::log(spread[s]/square[s]) + 0.5*at[s]*at[s]/spread[s];
      return out;
    }
    // Coordinates b in the basis, with precision C C' and mean C'^-1 m
    const std::size_t k = rest.basis.size()/H;
    Vec C(k*k), m(k), b(k), w(H);
    for (std::size_t i = 0; i < k; ++i) {
      const double* effect = &rest.effect[i*H];
      for (std::size_t h = 0; h < H; ++h) w[h] = P[h]*effect[h];
      m[i] = dot(E.data(), effect, H);
      for (std::size_t j = 0; j <= i; ++j) C[i*k + j] = dot(w.data(), &rest.effect[j*H], H);
      C[i*k + i] += inverse;
    }
    for (std::size_t i = 0; i < k; ++i) {
      for (std::size_t j = 0; j <= i; ++j) {
        const double value = C[i*k + j] - dot(&C[i*k], &C[j*k], j);
        C[i*k + j] = i == j ? std::sqrt(value) : value/C[j*k + j];
      }
      for (std::size_t l = 0; l < i; ++l) m[i] -= C[i*k + l]*m[l];
      m[i] /= C[i*k + i];
      out += std::log(C[i*k + i]);
    }
    if (draw) {
      for (std::size_t j = 0; j < k; ++j) {
        const double z = rng.normal();
        out -= 0.5*z*z;
        b[j] = m[j] + z;
      }
      for (std::size_t j = k; j-- > 0;) {
        for (std::size_t i = j + 1; i < k; ++i) b[j] -= C[i*k + j]*b[i];
        b[j] /= C[j*k + j];
      }
    } else {
      project(rest.basis, H, c.data(), b.data());
      for (std::size_t j = 0; j < k; ++j) {  // C'b - m
        double value = -m[j];
        for (std::size_t i = j; i < k; ++i) value += C[i*k + j]*b[i];
        out -= 0.5*value*value;
      }
    }
    std::fill(c.begin(), c.end(), 0.0);
    multiply(rest.basis, H, b.data(), c.data(), 1.0);
    return out;
  }

  // Switches one effect of a pair while the other stays in the model and takes
  // over its share of the variance and what it can carry of the effects. The
  // rest of the effects comes from the working model, the shift d from its
  // exact distribution. The working model is always read without the effect.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Toggle of an effect beside an included block
  //'
  //' Propose one gate change and transport the shared part of its effects.
  //'
  //' @section Model and estimand of toggle of an effect beside an included block:
  //' Block `A` remains active and `B` changes inclusion. In scaled innovation
  //' coordinates the model with both effects has \eqn{a=a_0+sLd} and
  //' \eqn{c=c_\perp-sRd}. The sign `sign` is \eqn{s}, and `without` is \eqn{a_0}.
  //' The target includes the actual observed likelihood.
  //'
  //' @section Derivation:
  //' 1. Shift both log variances by the signed log fraction of A. This preserves
  //'    the difference and has unit determinant. On closing, recover
  //'    \eqn{d_i=-s(R^\top c)_i/\|R_i\|^2} and install the model without B.
  //' 2. Always read the working residuals there. Draw or score \eqn{c_\perp} by
  //'    `EffectMoves::remainder()`. In the open state each independent shift has
  //'    precision \eqn{\|L_i\|^2/v_A+\|R_i\|^2/v_B} and mean \eqn{-s(L^\top
  //'    a_0)_i/(v_A\,\mathrm{precision}_i)} by completing the two prior squares.
  //' 3. The volume from shifts to B contributes \eqn{\sum_i\log\|R_i\|}. Add gate
  //'    log odds and the open minus closed scaled normal log priors. Subtract the
  //'    joint log proposal of shifts and remainder. This is `change` for opening
  //'    and its negative for closing.
  //' 4. Add the proposed minus old pair log prior and full log likelihood. Accept
  //'    by this log ratio or restore `old`. A closed innovation is redrawn from
  //'    its prior, which cancels.
  //'
  //' @section What must not change:
  //' The working model is read without B in both directions. Preserve the shift
  //' Jacobian even when the groups have unequal sizes.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
  //' @noRd
  void replace(const EffectPair& pair, int B, const GraphView& view, unsigned int chain, RNG& rng) {
    const int A = 1 - B;
    PairState state;
    if (!read_pair(pair, view, chain, state) || !state.in[A]) return;
    const EffectBlock& block = plan_.blocks[pair.blocks[B]];
    const std::size_t n = pair.size.size(), G = plan_.blocks[pair.blocks[A]].groups, H = block.groups;
    const Vec& L = A ? pair.right : pair.left;
    const Vec& R = B ? pair.right : pair.left;
    auto size = [&](int side, std::size_t i) { return side ? pair.size[i] : 1.0; };
    const double sign = A ? -1.0 : 1.0;
    const bool on = state.in[B];
    const Vec old = state.x;
    double at[2], to[2];
    for (int side = 0; side < 2; ++side) at[side] = std::log(state.v[plan_.blocks[pair.blocks[side]].leaf]);
    const double part = at[A] - std::log(std::exp(at[0]) + std::exp(at[1])), shift = on ? -part : part;
    for (int side = 0; side < 2; ++side) to[side] = at[side] + shift;
    const double* in = on ? at : to;
    const double* out = on ? to : at;
    const double prior = pair_prior(pair, at, state, chain), next = pair_prior(pair, to, state, chain);
    if (prior == -inf || next == -inf) return;
    double ratio = next - prior - view.logLikelihood(chain);
    std::copy(state.y.begin(), state.y.end(), state.x.begin());
    // The effects of A and B, the shift, and the effects of A without B
    Vec a(state.z[A], state.z[A] + G), c(H, 0.0), d(n), linear(n);
    for (double& value : a) value *= std::exp(0.5*at[A]);
    Vec without = a;
    auto install = [&](const Vec& effect, bool open) {
      for (std::size_t g = 0; g < G; ++g) state.z[A][g] = effect[g]*std::exp(-0.5*to[A]);
      for (std::size_t h = 0; h < H; ++h) state.z[B][h] = open ? c[h]*std::exp(-0.5*to[B]) : rng.normal();
      state.x[state.gate_at[B]] = open;
      view.setValue(state.x, chain);
    };
    if (on) {
      for (std::size_t h = 0; h < H; ++h) c[h] = state.z[B][h]*std::exp(0.5*at[B]);
      project(R, H, c.data(), d.data());
      for (std::size_t i = 0; i < n; ++i) d[i] *= -sign/size(B, i);
      multiply(L, G, d.data(), without.data(), -sign);
      install(without, false);
      ratio += view.logLikelihood(chain);
    }
    Vec e, p, P(H, 0.0), E(H, 0.0), rest = c;
    read_working(chain, e, p);
    for (std::size_t i = 0; i < e.size(); ++i) {
      const int h = block.rows[i];
      const double x = block.design[i];
      P[h] += p[i]*x*x;
      E[h] += p[i]*x*e[i];
    }
    double proposal = remainder(pair.rest[B], block, n, in[B], P, E, !on, rest, rng);
    if (std::isnan(proposal)) { view.setValue(old, chain); return; }
    project(L, G, without.data(), linear.data());
    double change = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      const double precision = size(A, i)*std::exp(-in[A]) + size(B, i)*std::exp(-in[B]);
      const double mean = -sign*linear[i]*std::exp(-in[A])/precision;
      if (!on) d[i] = mean + rng.normal()/std::sqrt(precision);
      proposal += 0.5*std::log(precision) - 0.5*precision*(d[i] - mean)*(d[i] - mean);
      change += 0.5*std::log(size(B, i));
    }
    Vec with = without;
    multiply(L, G, d.data(), with.data(), sign);
    if (!on) {
      c = rest;
      multiply(R, H, d.data(), c.data(), -sign);
      install(with, true);
      ratio += view.logLikelihood(chain);
    }
    auto normal = [](const Vec& value, double log_variance) {
      return -0.5*(static_cast<double>(value.size())*log_variance +
                   std::inner_product(value.begin(), value.end(), value.begin(), 0.0)*std::exp(-log_variance));
    };
    // log density with B minus without B
    change += log_odds(pair.gates[B], chain) + normal(with, in[A]) + normal(c, in[B]) - normal(without, out[A]) - proposal;
    ratio += on ? -change : change;
    if (!(std::log(rng.uniform()) < ratio)) view.setValue(old, chain);
  }

  // The variance of an integrated component against that of a sampled effect,
  // whose values follow their normal distribution in the working model
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Trade of sampled and integrated variances
  //'
  //' Move the variance allocation while keeping the standardized working residual
  //' fixed.
  //'
  //' @section Model and estimand of trade of sampled and integrated variances:
  //' Given other blocks, the sampled component has realized effect
  //' \eqn{u_g=f_g\sqrt{v_1}z_g} with known factor \eqn{f_g} and unit normal
  //' \eqn{z_g}. The other component with variance \eqn{v_2} is integrated in the
  //' likelihood. The target uses the full fitted observation density.
  //'
  //' @section Derivation:
  //' 1. Read the working means with the sampled effects removed. For design `x`,
  //'    row precision \eqn{p_i} and residual `base`, compute
  //' \deqn{P_g=(f_g^2v_1)^{-1}+\sum_{i\in g}p_ix_i^2,\qquad E_g=P_g^{-1}\sum_{i\in g}p_ix_i\,\mathrm{base}_i.}
  //' 2. Fix \eqn{q_g=(u_g-E_g)\sqrt{P_g}}. Recompute the working moments at each
  //'    candidate, then recover `u` and `z`. For nonzero factors the absolute
  //'    derivative of \eqn{z_g} with respect to \eqn{q_g} is
  //'    \eqn{1/(|f_g|\sqrt{v_1P_g})}. Leave zero factors alone.
  //' 3. Add the full log likelihood, gate log odds when open, tree log prior in
  //'    log variances and \eqn{-\sum_g(z_g^2+\log v_1+\log P_g)/2}, omitting fixed
  //'    factors.
  //' 4. The gate toggle shifts both log variances at fixed difference, with
  //'    opposite shift on reversal. The normal step in logit share at fixed total
  //'    is symmetric with unit absolute determinant as in
  //'    `EffectMoves::slice_pair()`. Accept each by the new minus old log density.
  //'    Restore the last accepted graph on rejection.
  //'
  //' @section What must not change:
  //' Use the correct sampled leaf and recompute the reverse working moments. The
  //' selection normalizer remains part of the full likelihood.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
  //' @noRd
  void trade(const Trade& own, unsigned int chain, RNG& rng, double& width, bool adapt) {
    const EffectBlock& block = plan_.blocks[own.block];
    const GraphView& view = *own.view;
    const std::size_t S = plan_.scale.shares.size(), G = block.groups;
    const double sd = block.loading.read_scalar(chain);
    if (!(sd > 0.0)) return;
    Vec x(view.length()), v, y(1 + S), p, base, u(G);
    view.getValue(x, chain);
    double* z = &x[1 + S];
    leaf_variances(plan_.scale, x.data(), v);
    bool in = !own.gate || x.back() == 1.0;
    double at[2] = {std::log(v[block.leaf]), std::log(v[own.leaf])};
    if (std::abs(sd - std::exp(0.5*at[0])) > 1e-6*sd) throw std::runtime_error("The variances of a joint move do not match the model");
    for (std::size_t g = 0; g < G; ++g) u[g] = block.group_factor[g]*sd*z[g];
    Vec kept = x;
    // The effects stay at the same standardized values q of their normal
    // distribution in the working model, which has precisions P and means E. The
    // working model is always read without these effects, at the variances in x.
    Vec P(G), E(G), q(G);
    auto moments = [&](const double* logs) {
      // The effect of a group with a zero factor is already zero.
      for (std::size_t g = 0; g < G; ++g) if (block.group_factor[g] != 0.0) z[g] = 0.0;
      view.setValue(x, chain);
      read_working(chain, base, p);
      std::fill(P.begin(), P.end(), 0.0);
      std::fill(E.begin(), E.end(), 0.0);
      for (std::size_t i = 0; i < base.size(); ++i) {
        P[block.rows[i]] += p[i]*block.design[i]*block.design[i];
        E[block.rows[i]] += p[i]*block.design[i]*base[i];
      }
      for (std::size_t g = 0; g < G; ++g) if (block.group_factor[g] != 0.0) {
        P[g] += std::exp(-logs[0])/(block.group_factor[g]*block.group_factor[g]);
        E[g] /= P[g];
      }
    };
    const double likelihood = view.logLikelihood(chain);
    moments(at);
    for (std::size_t g = 0; g < G; ++g) q[g] = (u[g] - E[g])*std::sqrt(P[g]);
    // Log density of the variances and q. The graph holds this state
    // afterwards, except at the start, where the likelihood is known.
    bool start = true;
    auto density = [&](const double* logs, bool open) {
      v[block.leaf] = std::exp(logs[0]);
      v[own.leaf] = std::exp(logs[1]);
      double out = tree_position(plan_.scale, v, y);
      if (out == -inf) return -inf;
      out += logs[0] + logs[1] + prior_density(plan_.scale.root, y[0], chain);
      for (std::size_t s = 0; s < S; ++s) out += prior_density(plan_.scale.shares[s], y[1 + s], chain);
      if (out == -inf) return -inf;
      if (own.gate) {
        x.back() = open;
        if (open) out += log_odds(own.gate, chain);
      }
      std::copy(y.begin(), y.end(), x.begin());
      if (!start) moments(logs);
      const double r = std::exp(0.5*logs[0]);
      for (std::size_t g = 0; g < G; ++g) if (block.group_factor[g] != 0.0) {
        u[g] = E[g] + q[g]/std::sqrt(P[g]);
        z[g] = u[g]/(block.group_factor[g]*r);
        out -= 0.5*z[g]*z[g] + 0.5*logs[0] + 0.5*std::log(P[g]);
      }
      if (!start) view.setValue(x, chain);
      out += start ? likelihood : view.logLikelihood(chain);
      return std::isnan(out) ? -inf : out;
    };
    double current = density(at, in), to[2];
    start = false;
    bool restore = true;
    auto move = [&](bool open) {
      const double proposed = std::isfinite(current) ? density(to, open) : -inf;
      const bool accept = std::log(rng.uniform()) < proposed - current;
      if (accept) {
        std::copy(to, to + 2, at);
        in = open;
        current = proposed;
        kept = x;
      }
      restore = !accept;
      return accept;
    };
    if (own.gate && own.free) {
      const double part = at[0] - std::log(std::exp(at[0]) + std::exp(at[1])), shift = in ? -part : part;
      to[0] = at[0] + shift;
      to[1] = at[1] + shift;
      move(!in);
    }
    if (in) {
      const double total = std::log(std::exp(at[0]) + std::exp(at[1])), logit = at[0] - at[1] + width*rng.normal();
      to[0] = total - std::log1p(std::exp(-logit));
      to[1] = total - std::log1p(std::exp(logit));
      const bool accept = move(in);
      if (adapt) width *= std::exp((accept - 0.4)/std::sqrt(static_cast<double>(steps_[chain])));
    }
    if (restore) view.setValue(kept, chain);
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Conditional variance of an excluded component
  //'
  //' Refresh dormant variance leaves conditional on the active ones.
  //'
  //' @section Model and estimand of conditional variance of an excluded component:
  //' When a gate is closed the data do not depend on that leaf at fixed remaining
  //' variances. Its conditional density follows from the entire tree prior.
  //'
  //' @section Derivation:
  //' 1. Multiply the old variance by \eqn{\exp(t)} and recover the original
  //'    coordinates with `tree_position()`.
  //' 2. Add the prior log densities and the log derivative `step` up to a fixed
  //'    constant. Slice in \eqn{t} and install the resulting root and shares
  //'    before the next leaf.
  //'
  //' @section What must not change:
  //' Changing a dormant leaf must preserve every active variance.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
  //' @noRd
  void redraw(const GraphView& view, unsigned int chain, RNG& rng) const {
    const std::size_t S = plan_.scale.shares.size();
    Vec x(1 + S), v, y(1 + S);
    view.getValue(x, chain);
    bool moved = false;
    for (std::size_t m = 0; m < plan_.scale.leaves; ++m) {
      if (plan_.leaf_gates[m]->value(chain)[0] == 1.0) continue;
      leaf_variances(plan_.scale, x.data(), v);
      const double old = v[m];
      auto density = [&](double step) {
        v[m] = old*std::exp(step);
        double out = v[m] > 0.0 ? tree_position(plan_.scale, v, y) : -inf;
        if (out == -inf) return -inf;
        out += step + prior_density(plan_.scale.root, y[0], chain);
        for (std::size_t s = 0; s < S; ++s) out += prior_density(plan_.scale.shares[s], y[1 + s], chain);
        return std::isnan(out) ? -inf : out;
      };
      double step = 0.0;
      for (int k = 0; k < 3; ++k) step = slice(density, step, 3.0, rng);
      if (density(step) == -inf) continue;
      x = y;
      moved = true;
    }
    if (moved) view.setValue(x, chain);
  }

public:
  // Model and derivation in `EffectMoves::update()`.
  EffectMoves(const EffectPlanData& plan, const jags::Graph& graph, unsigned int nchain) : plan_(plan), steps_(nchain, 0) {
    for (const StochasticNode* node : plan_.coefficients) need_normal(node, false);
    // JAGS keeps no copy of a scalar between updates, so another sampler may
    // own the nodes that move here.
    std::vector<StochasticNode*> parameters = plan_.scale.shares;
    if (plan_.scale.root) parameters.push_back(plan_.scale.root);
    for (const EffectBlock& block : plan_.blocks) parameters.insert(parameters.end(), block.covariance.begin(), block.covariance.end());
    for (const StochasticNode* node : parameters) if (node->length() != 1 || node->isDiscreteValued()) {
      throw std::runtime_error("Joint moves need continuous scalar parameters");
    }
    if (plan_.scale.root) check_root(plan_.scale.root, nchain);
    plan_.mean.validate_informative(graph);
    plan_.precision.validate_informative(graph);
    for (const StochasticNode* node : plan_.gates) need_independent(node);
    // Without all its nodes in the graph of the data, a move is left out.
    auto view = [&](const std::vector<StochasticNode*>& nodes) -> std::unique_ptr<GraphView> {
      for (StochasticNode* node : nodes) if (!graph.contains(node)) return nullptr;
      return std::make_unique<GraphView>(nodes, graph);
    };
    for (const EffectBlock& block : plan_.blocks) {
      for (const StochasticNode* node : block.innovations) need_normal(node, true);
      Views own;
      if (!block.units.empty()) {
        std::vector<StochasticNode*> nodes = plan_.coefficients;
        nodes.insert(nodes.end(), block.innovations.begin(), block.innovations.end());
        nodes.insert(nodes.end(), plan_.gates.begin(), plan_.gates.end());
        own.effects = view(nodes);
      }
      if (plan_.scale.root && block.leaf >= 0) {
        std::vector<StochasticNode*> nodes{plan_.scale.root};
        nodes.insert(nodes.end(), plan_.scale.shares.begin(), plan_.scale.shares.end());
        nodes.insert(nodes.end(), block.innovations.begin(), block.innovations.end());
        own.scale = view(nodes);
      }
      if (!block.covariance.empty()) {
        std::vector<StochasticNode*> nodes = block.covariance;
        nodes.insert(nodes.end(), block.innovations.begin(), block.innovations.end());
        own.covariance = view(nodes);
      }
      views_.push_back(std::move(own));
    }
    if (!plan_.leaf_gates.empty()) {
      std::vector<StochasticNode*> nodes{plan_.scale.root};
      nodes.insert(nodes.end(), plan_.scale.shares.begin(), plan_.scale.shares.end());
      tree_view_ = view(nodes);
    }
    for (const EffectPair& pair : plan_.pairs) {
      std::vector<StochasticNode*> nodes{plan_.scale.root};
      nodes.insert(nodes.end(), plan_.scale.shares.begin(), plan_.scale.shares.end());
      for (std::size_t b : pair.blocks) nodes.insert(nodes.end(), plan_.blocks[b].innovations.begin(), plan_.blocks[b].innovations.end());
      for (StochasticNode* gate : pair.gates) if (gate) {
        need_independent(gate);
        nodes.push_back(gate);
      }
      pair_views_.push_back(view(nodes));
    }
    if (!plan_.y.empty()) for (std::size_t b = 0; b < plan_.blocks.size(); ++b) {
      const EffectBlock& block = plan_.blocks[b];
      if (block.size != 1 || block.leaf < 0 || block.group_factor.empty()) continue;
      for (int m = 0; m < static_cast<int>(plan_.scale.leaves); ++m) {
        if (std::any_of(plan_.blocks.begin(), plan_.blocks.end(), [&](const EffectBlock& other) { return other.leaf == m; })) continue;
        Trade own;
        own.block = b;
        own.leaf = m;
        std::vector<StochasticNode*> nodes{plan_.scale.root};
        nodes.insert(nodes.end(), plan_.scale.shares.begin(), plan_.scale.shares.end());
        nodes.insert(nodes.end(), block.innovations.begin(), block.innovations.end());
        if (!plan_.leaf_gates.empty()) {
          own.gate = plan_.leaf_gates[m];
          own.free = plan_.leaf_free[m] == 1;
          nodes.push_back(own.gate);
        }
        own.view = view(nodes);
        if (own.view) trades_.push_back(std::move(own));
      }
    }
    if (!plan_.y.empty()) for (std::size_t k = 0; k < plan_.pairs.size(); ++k) for (int side = 0; side < 2; ++side) {
      if (pair_views_[k] && plan_.pairs[k].rest[side].known() && plan_.pairs[k].free[side]) {
        replacements_.emplace_back(k, side);
        // Correlated groups need a factorization, so many of them take turns.
        const double H = static_cast<double>(plan_.blocks[plan_.pairs[k].blocks[side]].groups);
        const double columns = static_cast<double>(plan_.pairs[k].rest[side].basis.size())/H;
        periods_.push_back(1 + static_cast<std::size_t>(columns*columns*(H/2 + columns/6)/2.5e5));
      }
    }
    trade_widths_.assign(nchain, Vec(trades_.size(), 1.0));
    for (unsigned int c = 0; c < nchain; ++c) {
      widths_.emplace_back();
      checks_.emplace_back(plan_.blocks.size() + plan_.pairs.size() + 1, 0);
      pair_widths_.emplace_back(plan_.pairs.size(), std::array<double, 3>{1.0, 1.0, 1.0});
      for (const EffectBlock& block : plan_.blocks) widths_.back().emplace_back(1 + block.covariance.size(), 0.5);
    }
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Sweep of joint random effect moves
  //'
  //' Compose the available conditional and Metropolis updates after the primary
  //' sweep.
  //'
  //' @section Model and estimand of sweep of joint random effect moves:
  //' The target is the joint graph posterior including every unit innovation,
  //' inclusion gate and covariance parameter. Each additional kernel preserves
  //' this distribution given the remaining coordinates.
  //'
  //' @section Derivation:
  //' 1. For usable loadings apply `EffectMoves::translate()`,
  //'    `EffectMoves::rescale()` and `EffectMoves::covariance()`. Check the
  //'    observed parents during early likelihood-invariant moves.
  //' 2. Rotate through pairs using `EffectMoves::exchange()` or
  //'    `EffectMoves::transfer()`. Schedule `EffectMoves::replace()` and
  //'    `EffectMoves::trade()` separately since they evaluate the likelihood.
  //' 3. Apply `EffectMoves::redraw()` last. A fixed sequence of invariant updates
  //'    is invariant, including identity steps for missing views.
  //'
  //' @section What must not change:
  //' Keep ordinary updates. Freeze widths after adaptation and keep scheduling
  //' independent of the outcomes of proposed moves.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
  //' @noRd
  void update(unsigned int chain, RNG& rng, bool adapt) {
    ++steps_[chain];
    std::vector<Loading> A;
    bool checked = false;
    auto run = [&](const GraphView* view, const std::function<void()>& move) {
      if (!view) return;
      std::vector<Vec> before;
      if (checked) before = data_parents(*view, chain);
      move();
      if (checked) check(before, *view, chain);
    };
    for (std::size_t b = 0; b < plan_.blocks.size(); ++b) {
      const EffectBlock& block = plan_.blocks[b];
      if (!loadings(block, chain, A)) continue;
      checked = checks_[chain][b]++ < 20;
      const Views& own = views_[b];
      run(own.effects.get(), [&] { translate(block, own, A, chain, rng); });
      run(own.scale.get(), [&] { rescale(block, own, chain, rng, widths_[chain][b][0], adapt); });
      run(own.covariance.get(), [&] { covariance(block, own, chain, rng, widths_[chain][b], adapt); });
    }
    // At most three pairs in turn: their number grows with the square of the effects.
    const std::size_t pairs = plan_.pairs.size();
    for (std::size_t j = 0; j < std::min<std::size_t>(pairs, 3); ++j) {
      const std::size_t k = (3*static_cast<std::size_t>(steps_[chain]) + j) % pairs;
      checked = checks_[chain][plan_.blocks.size() + k]++ < 20;
      const EffectPair& pair = plan_.pairs[k];
      const auto move = pair.same ? &EffectMoves::exchange : &EffectMoves::transfer;
      run(pair_views_[k].get(), [&] { (this->*move)(pair, *pair_views_[k], chain, rng, pair_widths_[chain][k], adapt); });
    }
    // These evaluate the likelihood, so an update makes only one of them.
    const std::size_t turn = steps_[chain]/2;
    if (!replacements_.empty() && (trades_.empty() || steps_[chain] % 2)) {
      const std::size_t k = turn % replacements_.size();
      const auto& own = replacements_[k];
      if (turn/replacements_.size() % periods_[k] == 0) replace(plan_.pairs[own.first], own.second, *pair_views_[own.first], chain, rng);
    } else if (!trades_.empty()) {
      const std::size_t k = turn % trades_.size();
      trade(trades_[k], chain, rng, trade_widths_[chain][k], adapt);
    }
    checked = checks_[chain].back()++ < 20;
    run(tree_view_.get(), [&] { redraw(*tree_view_, chain, rng); });
  }
};

class Followed final : public jags::Sampler {
  std::unique_ptr<jags::Sampler> first_;
  EffectMoves moves_;
  bool adapt_ = true;

public:
  Followed(std::unique_ptr<jags::Sampler> first, const EffectPlanData& plan, const jags::Graph& graph)
      : Sampler(new GraphView(first->nodes(), graph, true)), first_(std::move(first)),
        moves_(plan, graph, first_->nodes().front()->nchain()) {}
  void update(unsigned int chain, RNG* rng) override {
    // The additional conditional kernels are derived in `EffectMoves::update()`.
    first_->update(chain, rng);
    moves_.update(chain, *rng, adapt_);
  }
  void adaptOff() override {
    adapt_ = false;
    first_->adaptOff();
  }
  bool checkAdaptation() const override { return first_->checkAdaptation(); }
  bool isAdaptive() const override { return true; }
  std::string name() const override { return first_->name(); }
};

// For variances whose effects are integrated out of the likelihood. The data
// inform the components, so the total and the shares depend on each other.
class ComponentSampler final : public jags::Sampler {
  GraphView* view_;
  VarianceTree tree_;
  std::string name_;
  std::vector<Vec> widths_;  // chain, leaves and then original parameters
  std::vector<int> steps_;
  bool adapt_ = true;

public:
  // Model and derivation in `ComponentSampler::update()`.
  ComponentSampler(GraphView* view, const ResolvedGroup& group, unsigned int nchain)
      : Sampler(view), view_(view), tree_(*group.components), name_(qualified_method_name(group.ns_prefix, group.method)),
        widths_(nchain, Vec(tree_.leaves + 1 + tree_.shares.size(), 0.5)), steps_(nchain, 0) {
    for (const StochasticNode* node : view->nodes()) if (node->length() != 1 || node->isDiscreteValued()) {
      throw std::runtime_error("Variance components need continuous scalar parameters");
    }
    check_root(tree_.root, nchain);
    for (Vec& widths : widths_) widths[tree_.leaves] = 0.1;
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Marginal variance component updates
  //'
  //' Alternate original parameters and log leaf variances in a fully integrated
  //' model.
  //'
  //' @section Model and estimand of marginal variance component updates:
  //' The target is the graph conditional of the nonnegative root and shares,
  //' including the likelihood with all random effects integrated out.
  //'
  //' @section Derivation:
  //' 1. On one sweep slice the original SD and share coordinates in their declared
  //'    supports using `logFullConditional()`.
  //' 2. On the other sweep vary each log leaf variance by `step`. Add
  //'    `tree_position()` and `step` to the full conditional. This is the change
  //'    of measure up to a fixed constant.
  //' 3. Keep the last accepted graph. When the inverse tree is unavailable, skip
  //'    this direction and retain the original coordinate updates.
  //'
  //' @section What must not change:
  //' Near a split boundary the direct updates still apply. The log leaf proposal
  //' region does not define the prior support.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-generic-samplers.R` and
  //' `maths/checks/effect-identities.py`
  //' @noRd
  void update(unsigned int chain, RNG* rng) override {
    const std::size_t S = tree_.shares.size(), L = tree_.leaves;
    Vec x(1 + S), v, y(1 + S);
    view_->getValue(x, chain);
    double last = 0.0;  // log density of the parameters that the graph holds
    auto target = [&](const Vec& value) {
      view_->setValue(value, chain);
      last = view_->logFullConditional(chain);
      if (std::isnan(last)) last = -inf;
      return last;
    };
    double current = target(x);
    if (!std::isfinite(current)) throw std::runtime_error("Variance components are at a point without a finite density");
    // The last value that a slice evaluates is the one it returns, unless it
    // stays where it was.
    auto move = [&](const std::function<double(double)>& density, double at, double start, double& width) {
      const double value = slice(density, at, start, width, *rng);
      if (value == at) return false;
      current = last;
      if (adapt_) width += (std::max(3.0*std::abs(value - at), 1e-3) - width)/std::min(100, steps_[chain] + 5);
      return true;
    };
    Vec& widths = widths_[chain];
    // Slices the logarithm of one variance, given the others
    auto component = [&](std::size_t m) {
      leaf_variances(tree_, x.data(), v);
      const double here = tree_position(tree_, v, y), old = v[m];
      if (here == -inf) return;
      auto density = [&](double step) {
        v[m] = old*std::exp(step);
        const double jacobian = v[m] > 0.0 ? tree_position(tree_, v, y) : -inf;
        return jacobian == -inf ? -inf : target(y) + jacobian + step;
      };
      if (move(density, 0.0, current + here, widths[m])) x = y; else view_->setValue(x, chain);
    };
    // Slices the total or a share, which also reaches shares near 0 and 1
    auto coordinate = [&](std::size_t k) {
      double lower = 0.0, upper = 0.0;
      view_->nodes()[k]->support(&lower, &upper, 1, chain);
      const double old = x[k];
      auto density = [&](double value) {
        x[k] = value;
        return value > lower && value < upper ? target(x) : -inf;
      };
      if (!move(density, old, current, widths[L + k])) {
        x[k] = old;
        view_->setValue(x, chain);
      }
    };
    // The variances move better where the data inform the components, and the
    // original parameters where they say little about them.
    if (steps_[chain]++ % 2) for (std::size_t m = 0; m < L; ++m) component(m);
    else for (std::size_t k = 0; k <= S; ++k) coordinate(k);
  }
  void adaptOff() override { adapt_ = false; }
  bool checkAdaptation() const override { return true; }
  bool isAdaptive() const override { return true; }
  std::string name() const override { return name_; }
};

}  // namespace

jags::GraphView* group_view(const std::vector<StochasticNode*>& nodes, const std::vector<StochasticNode*>& spreads,
                            const jags::Graph& graph) {
  bool depends = false;
  for (StochasticNode* node : nodes) {
    const GraphView own({node}, graph);
    for (const StochasticNode* child : own.stochasticChildren()) {
      depends = depends || std::find(spreads.begin(), spreads.end(), child) != spreads.end();
    }
  }
  return new GraphView(nodes, graph, depends);
}

// Model and derivation in `ComponentSampler::update()`.
jags::Sampler* make_component_sampler(const ResolvedGroup& group, const jags::Graph& graph, unsigned int nchain,
                                      const std::shared_ptr<std::vector<RecordPtr>>& collector) {
  std::vector<StochasticNode*> nodes{group.components->root};
  nodes.insert(nodes.end(), group.components->shares.begin(), group.components->shares.end());
  auto sampler = std::make_unique<ComponentSampler>(group_view(nodes, {group.components->root}, graph), group, nchain);
  if (collector) for (unsigned int c = 0; c < nchain; ++c) {
    collector->push_back(std::make_shared<Record>(group.entries.front().id(), group.method, static_cast<int>(c),
                                                  static_cast<int>(nodes.size())));
  }
  return sampler.release();
}

// Model and derivation in `EffectMoves::update()`.
jags::Sampler* follow_with_effect_moves(std::unique_ptr<jags::Sampler> first, const EffectPlanData& plan,
                                        const jags::Graph& graph) {
  return new Followed(std::move(first), plan, graph);
}

}  // namespace bt
