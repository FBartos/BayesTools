// Within the Gaussian branches of a mixture, draw the branch, inclusion
// indicators, regression coefficients and positive slope together. Integrate
// the group effects before this draw and the update of the variances, then
// draw them conditionally in reverse order. A group can have several scalar
// innovations. Eliminating one must not mix rows of another grouping, hence
// the restriction to one grouping or two nested groupings.
//
// With a split variance an independent move trades the inclusion of the
// sampled effect against the total SD. Its Metropolis ratio uses the full
// likelihood, including selection, at both ends.
#include "gaussian_average.h"
#include "gaussian_joint.h"

#include <distribution/Distribution.h>
#include <rng/RNG.h>
#include <sampler/GraphView.h>

#include <cmath>
#include <limits>
#include <numeric>
#include <unordered_set>

namespace bt {
namespace {

using Node = jags::StochasticNode;
using jags::GraphView;
using jags::RNG;
using V = std::vector<double>;
constexpr double neg = -std::numeric_limits<double>::infinity();
double sq(double x) {
  return x * x;
}
double dot(const V& x, const V& y) {
  return std::inner_product(x.begin(), x.end(), y.begin(), 0.);
}
// Log integral of the standardized positive slope, including its half-normal constant.
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Normal integral over a positive slope
//'
//' Supplies the slope factor in `GaussianAverage::choose()`.
//'
//' @section Model and estimand of the half-line factor:
//' With unit quadratic coefficient and linear term `t` the required
//' log integral is \eqn{\log\int_0^\infty \sqrt{2/\pi}\exp(tz-z^2/2)\,dz}.
//'
//' @section Derivation:
//' 1. Take moment zero of `budget::log_half_moment()`.
//' 2. Add \eqn{\log\sqrt{2/\pi}} from the normalized half-normal prior.
//'
//' @section What must not change:
//' At zero tilt the log factor is zero. Keep the factor of two.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `tests/testthat/test-gaussian-average.R`.
//' @noRd
double tail(double t) {
  return budget::log_half_moment(0, t) + std::log(std::sqrt(2. / 3.14159265358979323846));
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Positive conditional normal draw
//'
//' Draws the standardized slope for `GaussianAverage::coefficients()`.
//'
//' @section Model and estimand of the positive slope:
//' Conditional on its branch, gates, scales and mixing precision, the
//' standardized slope has distribution \eqn{N(t,1)} restricted to positive values.
//'
//' @section Derivation:
//' 1. For nonnegative `t` reject nonpositive normal draws directly.
//' 2. Otherwise draw `z` from an exponential of rate
//'    \eqn{a=(\sqrt{t^2+4}-t)/2}. Dividing the target by that proposal gives
//'    a constant times \eqn{\exp(-(z-t-a)^2/2)}.
//' 3. Its maximum occurs at \eqn{z=t+a>0}. Accept when twice an independent
//'    unit exponential exceeds the squared distance to this maximum.
//'
//' @section What must not change:
//' Use the positive tail even when the fitted direction is negative.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' RoBMA's `tests/testthat/test-gaussian-average.R` checks the slope means.
//' @noRd
double positive(double t, RNG& r) {
  if (t >= 0.) {
    double z;
    do z = t + r.normal();
    while (z <= 0.);
    return z;
  }
  double a = .5 * (std::hypot(t, 2.) - t);
  for (;;) {
    double z = r.exponential() / a;
    if (2 * r.exponential() > sq(z - t - a)) return z;
  }
}
struct Cell {
  int mask, on;
  std::vector<int> active;
  V L, h, v[2];
  double score, sd[2], t[2];

  // Solve L' x = rhs with this pattern's lower Cholesky factor.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Triangular solve for a gate pattern
  //'
  //' Recovers a regression vector in `GaussianAverage::cells()`.
  //'
  //' @section Model and estimand of the triangular solution:
  //' For active columns with posterior precision \eqn{LL^\top}, return
  //' \eqn{x=L^{-\top}b} for `rhs` \eqn{b}.
  //'
  //' @section Derivation:
  //' 1. Solve rows of \eqn{L^\top x=b} from last to first, subtracting
  //'    known terms before dividing by the diagonal.
  //'
  //' @section What must not change:
  //' Index the active columns only.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-average.R`.
  //' @noRd
  V backsolve(V rhs) const {
    int k = active.size();
    for (int a = k - 1; a >= 0; a--) {
      for (int b = a + 1; b < k; b++) rhs[a] -= L[b * k + a] * rhs[b];
      rhs[a] /= L[a * k + a];
    }
    return rhs;
  }
};
struct Pick {
  int cell, branch;
  double logmass;
};

class GaussianAverage : public jags::Sampler {
  std::unique_ptr<jags::Sampler> base;
  std::unique_ptr<GraphView> view;
  std::vector<Node*> nodes;
  // Node order: branch, two slopes, coefficients, their gates, total
  // SD, its gate, optional shape coordinates, and group innovations.
  int n, p, q, groups, ngate, D;  // observations, fixed and random columns, groups, gates, fixed columns with slopes
  int gate, scale_node, scale_gate, shape, first_z;  // offsets in nodes
  AveragePlan::Type type;
  V prior, mass;
  std::vector<int> which;
  AveragePlan plan;
  const V& raw;
  int Q;  // number of scalar innovations per group, both terms
  std::vector<GaussianClusters> stage;
  std::vector<V> U;  // loading of each innovation, U = Z L
  std::unique_ptr<GraphView> component;
  V mult, P, offset;
  bool split, varying_residual;
  std::vector<int> checked;
  int parents = 0;
  static double finite(double x) {
    if (!std::isfinite(x))
      throw std::domain_error("Nonfinite Gaussian average conditional. Check outcome, predictor and prior units.");
    return x;
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Row variances for diagonal random effects
  //'
  //' Builds `mult` at fixed stick fractions.
  //'
  //' @section Model and estimand of the diagonal multiplier:
  //' Conditional on `sticks` and a selected residual variance, row \eqn{i}
  //' receives \eqn{k\sum_j p_j D_{ij}} times that variance, where `diagonal`
  //' contains the component diagonals \eqn{D} and the shares sum to one.
  //'
  //' @section Derivation:
  //' 1. Start `rest` at one. Component \eqn{j} takes fraction `a` of `rest`.
  //' 2. Add its contribution to `mult` and reduce `rest` by that share.
  //'    The final fraction is one.
  //'
  //' @section What must not change:
  //' The factor `k` makes equal shares reproduce the sum of the diagonals.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' RoBMA's `tests/testthat/test-gaussian-average.R` fits a diagonal model with the graph likelihood check.
  //' @noRd
  void refresh(unsigned chain) {
    if (type != AveragePlan::Diagonal) return;
    std::fill(mult.begin(), mult.end(), 0.);
    double rest = 1.;
    int k = plan.sticks.size() + 1;
    for (int j = 0; j < k; j++) {
      double a = j < k - 1 ? plan.sticks[j].read_scalar(chain) : 1.;
      for (int i = 0; i < n; i++) mult[i] += k * rest * a * plan.diagonal[i + n * j];
      rest *= 1. - a;
    }
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Which component receives the share
  //'
  //' Maps the graph coordinate to the sampled intercept.
  //'
  //' @section Model and estimand of the sampled share:
  //' Given a raw uniform variance fraction `value`, return the fraction
  //' assigned to the sampled component before applying the inclusion switches.
  //'
  //' @section Derivation:
  //' 1. In `SplitCluster` the graph assigns `value` to the integrated
  //'    component. Take its complement there and use `value` elsewhere.
  //'
  //' @section What must not change:
  //' Use the same orientation for the likelihood and the component proposal.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' RoBMA's `tests/testthat/test-gaussian-average.R` checks split variance inclusion.
  //' @noRd
  double share(double value) const { return type == AveragePlan::SplitCluster ? 1. - value : value; }
  // Likelihood at x with innovations 0..last-1 integrated. Whitening within the
  // groups of one innovation keeps the loadings of the next in their own groups.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Marginal rows after eliminating group effects
  //'
  //' Supplies the regression or the scale likelihood.
  //'
  //' @section Model and estimand of the partially integrated data:
  //' Given `x` and variance mask `on`, observations have mean
  //' \eqn{X\beta+\sum_s U_s z_s}, independent unit normal group innovations
  //' and diagonal residual precision `P`. Integrate the first `last` innovation
  //' columns. An omitted `beta` leaves the regression columns free.
  //'
  //' @section Derivation:
  //' 1. Form `U` as the declared random design times `loading()` or the
  //'    sampled intercept SD. Add the enabled residual variance `b` times
  //'    `mult` to the sampling variance. Already whitened rows have unit precision.
  //' 2. Subtract the fixed predictor and `extra` through `offset`.
  //' 3. At each stage `GaussianClusters::integrate()` removes one innovation
  //'    by a unit triangular transformation. Apply that same map to every
  //'    later column of `U`. The transformed precisions include the determinant.
  //'
  //' @section What must not change:
  //' Eliminate inner groups first. Each transformed row must retain one owner in every remaining term.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `maths/checks/gaussian-average.py` and RoBMA's `tests/testthat/test-gaussian-average.R`.
  //' @noRd
  GaussianJointData integrate(const V& x, int on, const V* beta, int last, const V* extra = nullptr) {
    double b = 0.;
    V L;
    if (varying_residual) {
      const double r = share(x[shape]);
      L = {(on & 1) ? x[scale_node] * std::sqrt(r) : 0.};
      if (split ? (on & 2) : on) b = sq(x[scale_node]) * (1. - r);
    } else {
      L = loading(x, on);
    }
    size_t at = 0;
    for (int s = 0; s < Q; s++) {
      std::fill(U[s].begin(), U[s].end(), 0.);
      for (int j = s; j < (s / q + 1) * q; j++) {
        double c = L[at++];
        const double* z = raw.data() + n * (D + 1 + j);
        for (int i = 0; i < n; i++) U[s][i] += c * z[i];
      }
    }
    for (int i = 0; i < n; i++) {
      P[i] = varying_residual ? 1. / (plan.variance[i] + b * mult[i]) : 1.;
      offset[i] = extra ? (*extra)[i] : 0.;
      if (beta)
        for (int j = 0; j < D; j++) offset[i] += raw[(j + 1) * n + i] * (*beta)[j];
    }
    GaussianJointData d{size_t(n), beta ? 0u : size_t(D), 0,       raw.data(), raw.data() + n,
                        P.data(),  offset.data(),         nullptr, nullptr,    nullptr};
    for (int s = 0; s < last; s++) {
      auto e = stage[s].integrate(d, U[s].data());
      for (int t = s + 1; t < Q; t++) stage[s].transform(d, U[s].data(), U[t].data(), U[t].data());
      d = e;
    }
    return d;
  }
  // Packed X' W X, negative X' W y, y' W y and log determinant.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Sufficient statistics of the transformed rows
  //'
  //' Packs the quadratic used by `GaussianAverage::cells()`.
  //'
  //' @section Model and estimand of the Gaussian quadratic:
  //' For the transformed `d` with precision \eqn{W}, the negative twice
  //' log likelihood up to a constant is \eqn{(y-Xb)^\top W(y-Xb)-\log|W|}.
  //'
  //' @section Derivation:
  //' 1. Expand by rows. Pack the lower triangle of \eqn{X^\top W X},
  //'    then \eqn{-X^\top W y}, \eqn{y^\top W y} and \eqn{-\sum_i\log w_i} in `state`.
  //'
  //' @section What must not change:
  //' The linear entries have a minus sign. The last two entries depend on the variance gates.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' RoBMA's `tests/testthat/test-gaussian-average.R` checks the integrated Gaussian mixture.
  //' @noRd
  V row_quadratic(const GaussianJointData& d) const {
    int off = D * (D + 1) / 2;
    V state(off + D + 2);
    for (int i = 0; i < n; i++) {
      double w = d.precision[i], y = d.y[i];
      state[off + D] += w * y * y;
      state[off + D + 1] -= std::log(w);
      for (int j = 0; j < D; j++) {
        double v = w * d.X[j * n + i];
        state[off + j] -= v * y;
        for (int k = 0; k <= j; k++) state[j * (j + 1) / 2 + k] += v * d.X[k * n + i];
      }
    }
    return state;
  }
  int flags(const V& x) const { return int(x[scale_gate]) + (split ? 2 * int(x[shape + 1]) : 0); }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Random coefficient loadings
  //'
  //' Builds the factor consumed by `GaussianAverage::integrate()`.
  //'
  //' @section Model and estimand of the Gaussian mixture loadings:
  //' Given the switches and total SD `t`, factor the enabled covariance as
  //' \eqn{LL^\top}. Equal SDs use correlation one half. A free pair has
  //' variances \eqn{2t^2s,2t^2(1-s)} and correlation `rho`.
  //'
  //' @section Derivation:
  //' 1. For a pair of SDs \eqn{a,b}, the rows of the lower factor are
  //'    \eqn{(a,0)} and \eqn{(b\rho,b\sqrt{1-\rho^2})}.
  //' 2. For three equal SDs the last row, divided by `t`, is
  //'    \eqn{(1/2,1/\sqrt{12},\sqrt{2/3})} by taking its two inner products
  //'    with the preceding rows and setting its length to one.
  //' 3. For nested pairs use one such two-row factor per level with SDs
  //'    scaled by the square roots of complementary shares.
  //'
  //' @section What must not change:
  //' Store the lower triangles by column. A closed gate removes its variance without redistributing it.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `maths/checks/gaussian-average.py` and RoBMA's `tests/testthat/test-gaussian-average.R`.
  //' @noRd
  V loading(const V& x, int on) const {
    if (type == AveragePlan::Nested) {
      double a = (on & 1) ? x[scale_node] * std::sqrt(x[shape]) : 0.;
      double b = (on & 2) ? x[scale_node] * std::sqrt(1. - x[shape]) : 0.;
      return {a, .5 * a, std::sqrt(.75) * a, b, .5 * b, std::sqrt(.75) * b};
    }
    double t = on ? x[scale_node] : 0.;
    if (type == AveragePlan::FreeCorrelation) {
      double s = x[shape], rho = x[shape + 1];
      return {t * std::sqrt(2 * s), t * std::sqrt(2 * (1 - s)) * rho, t * std::sqrt(2 * (1 - s) * (1 - rho * rho))};
    }
    if (q == 2) return {t, .5 * t, std::sqrt(.75) * t};
    if (q == 3) return {t, .5 * t, .5 * t, std::sqrt(.75) * t, t / std::sqrt(12.), t * std::sqrt(2. / 3.)};
    throw std::runtime_error("unsupported loadings");
  }
  // Gram matrix after integrating z. Cholesky once per gate pattern, two Schur complements.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Integrated regression scores for the Gaussian branches
  //'
  //' Enumerates the masks of the free location gates at one variance mask.
  //'
  //' @section Model and estimand of the gate scores:
  //' Given `on`, scales and slope precisions `lambda`, use the marginal
  //' rows of `GaussianAverage::integrate()` with precision \eqn{W}. Let \eqn{X}
  //' contain the active columns with normal prior precision \eqn{D}. For a
  //' slope column \eqn{z}, integrate the active coefficients at each slope.
  //'
  //' @section Derivation:
  //' 1. Take `state` from `GaussianAverage::row_quadratic()`. Factor
  //'    \eqn{LL^\top=D+X^\top W X} and set `h` to \eqn{L^{-1}X^\top W y}.
  //'    Completing the square gives the log mass at slope zero,
  //'    \deqn{\tfrac12(\log|W|-y^\top W y+\log|D|+\|h\|^2)-\sum_j\log L_{jj}.}
  //' 2. For `v` equal to \eqn{L^{-1}X^\top W z}, substitute \eqn{y-zs}.
  //'    The linear score and total precision of slope \eqn{s} are
  //'    \deqn{S=z^\top W y-v^\top h,\qquad I=\lambda+z^\top Wz-v^\top v.}
  //' 3. When subtraction nearly cancels, solve \eqn{b=L^{-\top}v},
  //'    \eqn{g=L^{-\top}h}. Expanding the residual products and using the
  //'    two normal equations gives the same quantities,
  //'    \deqn{S=(z-Xb)^\top W(y-Xg)+b^\top Dg,\quad I=\lambda+(z-Xb)^\top W(z-Xb)+b^\top Db.}
  //' 4. Store `sd` equal to \eqn{1/\sqrt I} and `t` equal to \eqn{S/\sqrt I}
  //'    for each slope separately.
  //'
  //' @section What must not change:
  //' Keep the prior products in both residual formulas. Vary shared indicators as units and retain `fixed`.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `maths/checks/gaussian-average.py` checks the determinant and quadratic.
  //' RoBMA's `tests/testthat/test-gaussian-average.R` checks a shared factor in a six-switch draw.
  //' @noRd
  void cells(std::vector<Cell>& all, const V& x, int on, int vary, int fixed, const double* lambda) {
    auto d = integrate(x, on, nullptr, Q);
    V state = row_quadratic(d);
    int off = D * (D + 1) / 2;
    auto Q = [&](int a, int b) {
      if (a < b) std::swap(a, b);
      return state[a * (a + 1) / 2 + b];
    };
    int sub = vary;
    for (;;) {
      Cell c;
      c.mask = sub | fixed;
      c.on = on;
      for (int j = 0; j < p; j++)
        if (c.mask & (1 << which[j])) c.active.push_back(j);
      int k = c.active.size();
      c.L.resize(k * k);
      c.h.resize(k);
      c.score = -.5 * (state[off + D] + state[off + D + 1]);
      for (int a = 0; a < k; a++) {
        int j = c.active[a];
        for (int b = 0; b <= a; b++) {
          double s = Q(j, c.active[b]);
          for (int l = 0; l < b; l++) s -= c.L[a * k + l] * c.L[b * k + l];
          c.L[a * k + b] = a == b ? std::sqrt(s + prior[j]) : s / c.L[b * k + b];
        }
        double h = -state[off + j];
        for (int l = 0; l < a; l++) h -= c.L[a * k + l] * c.h[l];
        c.h[a] = h / c.L[a * k + a];
        c.score += .5 * (std::log(prior[j]) + sq(c.h[a])) - std::log(c.L[a * k + a]);
      }
      for (int m = 0; m < 2; m++) {
        auto& v = c.v[m];
        v.resize(k);
        for (int a = 0; a < k; a++) {
          double s = Q(p + m, c.active[a]);
          for (int l = 0; l < a; l++) s -= c.L[a * k + l] * v[l];
          v[a] = s / c.L[a * k + a];
        }
        const double total = Q(p + m, p + m) + lambda[m];
        double information = total - dot(v, v);
        double score = -state[off + p + m] - dot(v, c.h);
        // When the locations explain nearly all of a slope, subtracting
        // fitted sums can lose the remaining precision. At a rounding
        // scale above 1e-5, use the equivalent residual and prior products.
        if (!(information > 1e5 * n * std::numeric_limits<double>::epsilon() * total)) {
          const V b = c.backsolve(v), g = c.backsolve(c.h);
          information = lambda[m];
          score = 0.;
          for (int a = 0; a < k; a++) {
            double w = prior[c.active[a]] * b[a];
            information += w * b[a];
            score += w * g[a];
          }
          for (int i = 0; i < n; i++) {
            double z = d.X[(p + m) * n + i], y = d.y[i];
            for (int a = 0; a < k; a++) {
              double column = d.X[c.active[a] * n + i];
              z -= column * b[a];
              y -= column * g[a];
            }
            information += d.precision[i] * z * z;
            score += d.precision[i] * z * y;
          }
        }
        c.sd[m] = 1. / std::sqrt(information);
        c.t[m] = score * c.sd[m];
      }
      all.push_back(std::move(c));
      if (!sub) break;
      sub = (sub - 1) & vary;
    }
  }
  // Integrate each slope over its positive half-line. The prior masses
  // of the gate patterns cancel because every gate has probability 1/2.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Masses of labels and gate patterns
  //'
  //' Normalizes the finite conditional law for `GaussianAverage::draw()`.
  //'
  //' @section Model and estimand of the conditional label probabilities:
  //' Among labels 1, 8 and 9, condition on the two mixing precisions and
  //' scale coordinates. Each mask has the same prior probability. Label prior
  //' weights are `mass` and the slope-free log integral is `c.score`.
  //'
  //' @section Derivation:
  //' 1. Multiply the slope-free mass by its label weight.
  //' 2. For a positive slope put \eqn{s=z\,\mathrm{sd}}. Its half-normal density
  //'    contributes \eqn{\sqrt{\lambda}\,\mathrm{sd}} times the integral in `tail()`
  //'    with tilt `c.t`. An absent slope integrates to one.
  //' 3. Store the log masses and sum their exponentials after subtracting `mx`.
  //'
  //' @section What must not change:
  //' Keep the half-normal constant and the change of scale. Invalid masses cannot be dropped from the sum.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-average.R` and RoBMA's `tests/testthat/test-gaussian-average.R`.
  //' @noRd
  double choose(const std::vector<Cell>& all, const double* lambda, std::vector<Pick>& out) const {
    double mx = neg;
    for (int j = 0; j < (int)all.size(); j++) {
      const Cell& c = all[j];
      for (int b : {1, 8, 9}) {
        double w = c.score + std::log(mass[b - 1]);
        if (b > 1) {
          int m = b - 8;
          w += std::log(std::sqrt(lambda[m]) * c.sd[m]) + tail(c.t[m]);
        }
        finite(w);
        out.push_back({j, b, w});
        mx = std::max(mx, w);
      }
    }
    double sum = 0.;
    for (auto& a : out) sum += std::exp(a.logmass - mx);
    return mx + std::log(sum);
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Sampling a Gaussian branch and mask
  //'
  //' Uses the conditional probabilities from `GaussianAverage::choose()`.
  //'
  //' @section Model and estimand of the discrete draw:
  //' Given log masses `out` and their log normalizer `logsum`, choose
  //' one joint index with probability proportional to its mass.
  //'
  //' @section Derivation:
  //' 1. Subtract normalized probabilities from a uniform variate until
  //'    it crosses zero. The last cell receives the remaining interval.
  //'
  //' @section What must not change:
  //' Draw the branch and both sets of gates from the same cell.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' RoBMA's `tests/testthat/test-gaussian-average.R` checks the branch and inclusion probabilities.
  //' @noRd
  Pick draw(const std::vector<Pick>& out, double logsum, RNG& r) const {
    double u = r.uniform();
    for (auto a : out)
      if ((u -= std::exp(a.logmass - logsum)) <= 0.) return a;
    return out.back();
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Conditional coefficients of a Gaussian mixture cell
  //'
  //' Restores active and dormant coefficients after choosing the cell.
  //'
  //' @section Model and estimand of the conditional regression:
  //' Given the cell, integrate the active regression for the slope draw.
  //' Given that slope, the active coefficient vector has normal precision
  //' \eqn{LL^\top}. Dormant raw nodes have their prior laws.
  //'
  //' @section Derivation:
  //' 1. Apply the mask. For branch 8 or 9 multiply `positive()` by `c.sd`
  //'    for that slope. Draw each absent half-Cauchy from the absolute ratio
  //'    of independent standard normals times its prior scale.
  //' 2. Inactive normal nodes get prior draws but their fitted entries stay zero.
  //' 3. With active slope \eqn{s} and independent standard normal \eqn{\xi},
  //'    solve \eqn{L^\top\beta=h-vs+\xi} using `c.h` and `c.v` from
  //'    `GaussianAverage::cells()`. This gives covariance \eqn{(LL^\top)^{-1}}.
  //'
  //' @section What must not change:
  //' Distinguish raw `x` from the gated predictor `beta`. Never feed an inactive slope to the solve.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' RoBMA's `tests/testthat/test-gaussian-average.R` checks the posterior coefficient means.
  //' @noRd
  V coefficients(V& x, const Cell& c, int b, RNG& r) const {
    V beta(D);
    x[0] = b;
    for (int a = 0; a < ngate; a++) x[gate + a] = (c.mask >> a) & 1;
    x[scale_gate] = c.on & 1;
    if (split) x[shape + 1] = c.on >> 1;
    for (int m = 0; m < 2; m++) {
      if (b == m + 8) {
        x[1 + m] = beta[p + m] = positive(c.t[m], r) * c.sd[m];
      } else {
        const double numerator = r.normal();
        const double denominator = r.normal();
        x[1 + m] = std::abs(numerator / denominator) / std::sqrt(prior[p + m]);
      }
    }
    int k = c.active.size();
    for (int j = 0; j < p; j++)
      if (!x[gate + which[j]]) x[3 + j] = r.normal() / std::sqrt(prior[j]);
    for (int a = k - 1; a >= 0; a--) {
      double h = c.h[a] + r.normal() - c.v[0][a] * beta[p] - c.v[1][a] * beta[p + 1];
      for (int l = a + 1; l < k; l++) h -= c.L[l * k + a] * beta[c.active[l]];
      int j = c.active[a];
      x[3 + j] = beta[j] = h / c.L[a * k + a];
    }
    return beta;
  }
  // Slice on the original raw coordinates. Integrate z only, one RHS.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Conditional SD, share and correlation
  //'
  //' Updates the variance coordinates before restoring innovations.
  //'
  //' @section Model and estimand of the variance slice:
  //' Condition on `beta` and the indicators. The SD has half-normal precision
  //' `prior[D]`. Shares and any free correlation are uniform on their supports.
  //' Group innovations remain integrated out.
  //'
  //' @section Derivation:
  //' 1. With all gates off the likelihood is constant in these coordinates,
  //'    so draw their priors.
  //' 2. Otherwise `GaussianAverage::integrate()` returns residuals and precisions
  //'    at the candidate. The log density up to a constant is
  //'    \deqn{\tfrac12[-\tau^2\,\mathrm{prior}[D]+\sum_i(\log w_i-w_i r_i^2)].}
  //' 3. For each coordinate draw `level` by subtracting a unit exponential,
  //'    randomize the initial bracket and the split of the stepping budget,
  //'    then shrink rejected intervals towards `start` until inside the slice.
  //'
  //' @section What must not change:
  //' Use the original coordinates without a log-scale Jacobian. Retain the precision determinant.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' RoBMA's `tests/testthat/test-gaussian-average.R` checks the two-arm model.
  //' @noRd
  void scales(V& x, const V& beta, RNG& r) {
    // When all variance gates are closed the unobserved values have
    // their original priors. Otherwise update them on their native scales.
    if (!flags(x)) {
      x[scale_node] = std::abs(r.normal()) / std::sqrt(prior[D]);
      if (type != AveragePlan::FixedCorrelation) x[shape] = r.uniform();
      if (type == AveragePlan::FreeCorrelation) x[shape + 1] = 2 * r.uniform() - 1.;
      return;
    }
    auto score = [&]() {
      if (!(x[scale_node] > 0.) ||
          (type != AveragePlan::FixedCorrelation &&
           !(x[shape] > 0. && x[shape] < 1. && (type != AveragePlan::FreeCorrelation || std::abs(x[shape + 1]) < 1.))))
        return neg;
      auto d = integrate(x, flags(x), &beta, Q);
      double s = -sq(x[scale_node]) * prior[D];
      for (int i = 0; i < n; i++) s += std::log(d.precision[i]) - d.precision[i] * sq(d.y[i]);
      return finite(.5 * s);
    };
    double current = finite(score());
    const int count = 1 + (type != AveragePlan::FixedCorrelation) + (type == AveragePlan::FreeCorrelation);
    for (int j = 0; j < count; ++j) {
      int at = j == 0 ? scale_node : shape + j - 1;
      double width = j == 0 ? .25 / std::sqrt(prior[D]) : (varying_residual ? .25 : .12);
      double start = x[at], level = current - r.exponential();
      double lo = start - width * r.uniform(), hi = lo + width;
      int left = int(32 * r.uniform()), right = 31 - left;
      while (left-- > 0) {
        x[at] = lo;
        if (score() <= level) break;
        lo -= width;
      }
      while (right-- > 0) {
        x[at] = hi;
        if (score() <= level) break;
        hi += width;
      }
      for (int attempt = 0;; ++attempt) {
        if (attempt == 1024) throw std::runtime_error("Gaussian slice could not resolve the conditional support");
        x[at] = lo + (hi - lo) * r.uniform();
        current = score();
        if (current >= level) break;
        if (x[at] < start)
          lo = x[at];
        else
          hi = x[at];
      }
    }
  }
  // Place of innovation s of group g among the nodes.
  int node(int s, int g) const { return first_z + (s < q ? 0 : groups * q) + g * q + s % q; }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Reverse draw of group innovations
  //'
  //' Completes the partially collapsed update.
  //'
  //' @section Model and estimand of the innovation conditional:
  //' Given final `beta` and scales, draw all independent-prior Gaussian
  //' innovations conditional on the observations, in reverse elimination order.
  //'
  //' @section Derivation:
  //' 1. Subtract the contribution `drawn` of later innovations. Integrate
  //'    earlier ones to obtain rows with residuals \eqn{r_i}, precisions
  //'    \eqn{w_i} and loadings \eqn{u_i} for stage `s`.
  //' 2. Within each group, `GaussianClusters::integrate()` gives
  //'    \eqn{h=1+\sum_i w_i u_i^2}. Draw a normal with mean
  //'    \eqn{\sum_i w_i u_i r_i/h} and variance \eqn{1/h}.
  //' 3. Rebuild the original loadings before adding the draw to `drawn`.
  //'
  //' @section What must not change:
  //' A zero loading gives a prior draw. Later stages must use the final variance coordinates.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' RoBMA's `tests/testthat/test-gaussian-average.R` checks the difference between two restored innovations.
  //' @noRd
  void restore(V& x, const V& beta, RNG& r) {
    V drawn(n), zero(n), z(std::max(groups, parents));
    for (int s = Q - 1; s >= 0; s--) {
      auto d = integrate(x, flags(x), &beta, s, &drawn);
      if (!d.offset) d.offset = zero.data();
      stage[s].integrate(d, U[s].data());
      stage[s].restore(d, U[s].data(), nullptr, nullptr, z.data(), r);
      integrate(x, flags(x), &beta, 0);
      for (int i = 0; i < n; i++) drawn[i] += U[s][i] * z[stage[s].owner[i]];
      for (int g = 0; g < (s < q ? groups : parents); g++) x[node(s, g)] = z[g];
    }
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Conditional likelihood on declared rows
  //'
  //' Checks the Gaussian likelihood against the observation graph.
  //'
  //' @section Model and estimand of the conditional graph score:
  //' At state `x`, condition on every innovation. For each declared row
  //' the mean is its gated regression plus the loaded group effects.
  //'
  //' @section Derivation:
  //' 1. Use `GaussianAverage::integrate()` with zero stages to form `P` and `offset`.
  //' 2. Subtract the contributions of `U` to obtain `e` and sum
  //'    \eqn{(\log P_i-P_i e_i^2)/2}. A fixed whitening determinant cancels in differences.
  //'
  //' @section What must not change:
  //' Do not integrate any innovation in the comparison with the graph.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-average.R`.
  //' @noRd
  double full(const V& x) {
    V beta(D);
    for (int j = 0; j < p; j++)
      if (x[gate + which[j]]) beta[j] = x[3 + j];
    if (x[0] >= 8) beta[p + int(x[0]) - 8] = x[int(x[0]) - 7];
    integrate(x, flags(x), &beta, 0);
    double total = 0.;
    for (int i = 0; i < n; i++) {
      double e = raw[i] - offset[i];
      for (int s = 0; s < Q; s++) e -= U[s][i] * x[node(s, stage[s].owner[i])];
      total += .5 * (std::log(P[i]) - P[i] * e * e);
    }
    return total;
  }
  // The target expressed in (effective SD, raw share, gate, z) minus the
  // log proposal in (share, z) given the effective SD and proposed gate.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Density correction for the sampled component
  //'
  //' Evaluates both directions of `GaussianAverage::propose()`.
  //'
  //' @section Model and estimand of the component proposal density:
  //' At fixed effective SD, propose a share and standardized effects `z`.
  //' The target contains the full graph likelihood, the half-normal SD prior
  //' and independent standard normal effects. Return log target minus log
  //' proposal including the SD transformation, up to a common constant.
  //'
  //' @section Derivation:
  //' 1. Start with \eqn{\log\tau-\mathrm{prior}[D]\tau^2/2}. When the
  //'    gate is off the innovation proposal is its prior.
  //' 2. Otherwise read means `m` at zero innovations. With loading `a`,
  //'    Gaussian rows give \eqn{h=1+a^2\sum P_i}, \eqn{q=a\sum P_i(y_i-m_i)} per group.
  //' 3. For selection, the normalizing mass is
  //'    \eqn{Z=w_6+\sum_l(w_l-w_{l+1})\Phi(t_l)} using the signed standardized
  //'    distance `t` to each cut. At \eqn{z_0=q/h}, `grad` and `curv` are
  //'    the first two derivatives of \eqn{\log Z} in the innovation.
  //'    Subtracting its Taylor expansion adds `curv` to `h` and
  //'    \eqn{\mathrm{curv}\,z_0-\mathrm{grad}} to `q`.
  //' 4. Draw or evaluate \eqn{N(q/h,1/h)}. The prior minus proposal log density
  //'    adds \eqn{[h(z-q/h)^2-\log h-z^2]/2}. Add the exact graph log likelihood.
  //'
  //' @section What must not change:
  //' Rebuild the proposal at both ends using zero innovations. Curvature affects the proposal only.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `maths/checks/gaussian-average.py` and RoBMA's `tests/testthat/test-gaussian-average.R`.
  //' @noRd
  double evaluate(V& x, unsigned chain, RNG& rng, bool draw, const V& w) {
    double r = share(x[1]);
    bool on = x[2] != 0.;
    int k = groups;
    const double *y = plan.observed.data(), *se = y + n, *cuts = se + n;
    double sign = cuts[5];
    double result = std::log(x[0]) - .5 * prior[D] * sq(x[0]);
    if (!on) {
      if (draw)
        for (int j = 0; j < k; j++) x[3 + j] = rng.normal();
    } else {
      V zero = x, m, P;
      std::fill(zero.begin() + 3, zero.end(), 0.);
      component->setValue(zero, chain);
      plan.mean.read(chain, m);
      plan.precision.read(chain, P);
      double a = x[0] * std::sqrt(r);
      // A one-column regression in each group at zero innovations.
      V h(k, 1.), q(k);
      for (int i = 0; i < n; i++) {
        int g = stage[0].owner[i];
        h[g] += a * a * P[i];
        q[g] += a * P[i] * (y[i] - m[i]);
      }
      // One Newton step from the Gaussian mode using the first two
      // derivatives of the row selection normalizer. Proposal only.
      if (!w.empty()) {
        V z(k);
        for (int j = 0; j < k; j++) z[j] = q[j] / h[j];
        for (int i = 0; i < n; i++) {
          int g = stage[0].owner[i];
          double mu = m[i] + a * z[g], root = std::sqrt(P[i]);
          double Z = w[5], d = 0., dd = 0.;
          for (int l = 0; l < 5; l++)
            if (w[l] != w[l + 1]) {
              double t = (sign * mu - cuts[l] * se[i]) * root;
              double f = (w[l] - w[l + 1]) * .3989422804014327 * std::exp(-.5 * t * t);
              Z += (w[l] - w[l + 1]) * .5 * std::erfc(-t / std::sqrt(2.));
              d += f;
              dd -= t * f;
            }
          double grad = sign * a * root * d / Z;
          double curv = a * a * P[i] * dd / Z - grad * grad;
          q[g] += curv * z[g] - grad;
          h[g] += curv;
        }
      }
      for (int j = 0; j < k; j++) {
        if (!(h[j] > 0.)) throw std::domain_error("invalid proposal precision");
        double center = q[j] / h[j];
        double& z = x[3 + j];
        if (draw) z = center + rng.normal() / std::sqrt(h[j]);
        result += .5 * (h[j] * sq(z - center) - std::log(h[j]) - sq(z));
      }
    }
    component->setValue(x, chain);
    return result + component->logLikelihood(chain);
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Effective SD multiplier
  //'
  //' Defines the coordinate held by `GaussianAverage::propose()`.
  //'
  //' @section Model and estimand of the preserved scale:
  //' For sampled share `r` and gate `x[2]`, retain the integrated share
  //' in the mapping even when its own switch is closed.
  //'
  //' @section Derivation:
  //' 1. Sum the fractions \eqn{1-r+r\,x_2} and take a square root to
  //'    convert a variance multiplier to an SD multiplier.
  //'
  //' @section What must not change:
  //' This is a proposal coordinate. The graph still applies both switches.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `maths/checks/gaussian-average.py` and RoBMA's `tests/testthat/test-gaussian-average.R`.
  //' @noRd
  double scale(const V& x) const {
    double r = share(x[1]);
    return std::sqrt(1. - r + r * x[2]);
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Trading a sampled component against the total SD
  //'
  //' Moves the sampled gate, fraction and innovations at a fixed label.
  //'
  //' @section Model and estimand of the component acceptance ratio:
  //' Given all other variables, preserve \eqn{d=\tau f(r,g)} with
  //' \eqn{f} from `GaussianAverage::scale()`. Target the original posterior
  //' of the split model including its selection likelihood.
  //'
  //' @section Derivation:
  //' 1. Flip the sampled gate with probability 0.7. Otherwise keep an open
  //'    gate or stay put if closed. These probabilities agree in reverse.
  //'    Propose a fresh uniform share with the same reverse density.
  //' 2. Set \eqn{\tau'=\tau f(r,g)/f(r',g')}. At fixed `d` the coordinate
  //'    density includes \eqn{1/f=\tau/d}, hence the Jacobian ratio
  //'    \eqn{\tau'/\tau}.
  //' 3. `GaussianAverage::evaluate()` supplies `a` at the old state and `b`
  //'    at the proposed state including their innovation proposals.
  //'    Accept with probability \eqn{\min(1,\exp(b-a))}, restoring `old` otherwise.
  //'
  //' @section What must not change:
  //' Keep the SD Jacobian and the reverse innovation density. Both proposal laws must exist.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `maths/checks/gaussian-average.py` and RoBMA's `tests/testthat/test-gaussian-average.R`.
  //' @noRd
  void propose(unsigned chain, RNG& rng, int label) {
    V old(groups + 3), w;
    component->getValue(old, chain);
    if (label >= 2 && label <= 7) plan.weight[label - 2].read(chain, w);
    V next = old;
    if (rng.uniform() < .7)
      next[2] = 1. - old[2];
    else if (!next[2])
      return;
    next[1] = rng.uniform();
    // Preserve the effective SD. The Jacobian tau'/tau enters via
    // log(tau) in evaluate. The gate flip and uniform shares cancel.
    next[0] = old[0] * scale(old) / scale(next);

    try {
      finite(next[0]);
      double a = finite(evaluate(old, chain, rng, false, w));
      double b = finite(evaluate(next, chain, rng, true, w));
      if (std::log(rng.uniform()) < finite(b - a)) return;
    } catch (const std::domain_error&) {
      // A conditional proposal must exist at both ends of a move.
    }
    component->setValue(old, chain);
  }

 public:
  GaussianAverage(std::unique_ptr<jags::Sampler> first, const AveragePlan& spec, const jags::Graph& graph)
      : Sampler(new GraphView(first->nodes(), graph, true)),
        base(std::move(first)),
        nodes(spec.nodes),
        plan(spec),
        raw(plan.design) {
    type = spec.type;
    const auto& group = spec.group;
    const auto& group2 = spec.second;
    const auto valid = [](bool ok) {
      if (!ok) throw std::runtime_error("Invalid Gaussian average declaration");
    };
    constexpr size_t limit = std::numeric_limits<int>::max();
    valid(!group.empty() && !spec.gates.empty() && group.size() <= limit && spec.gates.size() <= limit &&
          spec.design.size() <= limit && spec.diagonal.size() <= limit && nodes.size() <= limit);
    n = group.size();
    p = spec.gates.size();
    groups = *std::max_element(group.begin(), group.end());
    if (!group2.empty()) parents = *std::max_element(group2.begin(), group2.end());
    ngate = *std::max_element(spec.gates.begin(), spec.gates.end());
    valid(ngate >= 1 && ngate <= 12 && *std::min_element(spec.gates.begin(), spec.gates.end()) >= 1);
    valid(groups >= 1 && groups <= n && parents >= 0 && parents <= n);
    // Products for the packed Gram matrix and the dense Cholesky use int offsets.
    valid((double(p) + 2.) * (double(p) + 3.) <= limit);
    varying_residual =
        type == AveragePlan::Cluster || type == AveragePlan::SplitCluster || type == AveragePlan::Diagonal;
    split = type == AveragePlan::Nested || type == AveragePlan::SplitCluster || type == AveragePlan::Diagonal;
    D = p + 2;
    gate = 3 + p;
    scale_node = gate + ngate;
    scale_gate = scale_node + 1;
    shape = scale_gate + 1;
    first_z = shape + (type != AveragePlan::FixedCorrelation) + (split || type == AveragePlan::FreeCorrelation);
    which = spec.gates;
    for (int& a : which) --a;
    Q = static_cast<int>(raw.size() / n) - D - 1;
    q = parents ? Q / 2 : Q;
    if (type == AveragePlan::FixedCorrelation)
      valid(Q == 2 || Q == 3);
    else if (type == AveragePlan::Nested)
      valid(Q == 4);
    else
      valid(Q == (varying_residual ? 1 : 2));
    valid(raw.size() == size_t(n) * (D + 1 + Q) && nodes.size() == first_z + size_t(q) * (size_t(groups) + parents));
    valid(group2.empty() ? type != AveragePlan::Nested
                         : type == AveragePlan::Nested && parents && group2.size() == group.size());
    valid(spec.variance.size() == (varying_residual ? group.size() : 0));
    for (double v : spec.variance) valid(v > 0. && std::isfinite(v));
    for (double v : spec.diagonal) valid(v >= 0. && std::isfinite(v));
    for (double v : raw) valid(std::isfinite(v));
    valid(type == AveragePlan::Diagonal
              ? !spec.sticks.empty() && spec.diagonal.size() == group.size() * (spec.sticks.size() + 1)
              : spec.diagonal.empty() && spec.sticks.empty());
    for (const auto& stick : spec.sticks) valid(stick.len == 1);
    valid(std::unordered_set<Node*>(nodes.begin(), nodes.end()).size() == nodes.size());
    for (auto* node : nodes) valid(node->length() == 1);
    if (parents) {
      std::vector<int> outer(groups + 1);
      for (int i = 0; i < n; ++i) {
        valid(group[i] >= 1 && group[i] <= groups);
        int& a = outer[group[i]];
        valid(!a || a == group2[i]);
        a = group2[i];
      }
    }
    // Read precisions and label masses from the actual graph. The R
    // declaration certifies the prior families, bounds and gate ownership.
    valid(!jags::isBounded(nodes[0]) && nodes[0]->distribution()->name() == "dcat" &&
          nodes[0]->parents()[0]->isFixed() && nodes[0]->parents()[0]->length() == 9);
    const double* weights = nodes[0]->parents()[0]->value(0);
    mass.assign(weights, weights + 9);
    for (double w : mass) valid(w > 0. && std::isfinite(w));
    auto prec = [&](int j, const char* distribution) {
      const auto* node = nodes[j];
      valid(node->distribution()->name() == distribution && node->parents().size() >= 2 &&
            node->parents()[0]->isFixed() && node->parents()[0]->value(0)[0] == 0. && node->parents()[1]->isFixed() &&
            node->parents()[1]->value(0)[0] > 0.);
      return finite(node->parents()[1]->value(0)[0]);
    };
    auto fixed_prior = [&](int j, const char* family, double a, double b = 0.) {
      auto* node = nodes[j];
      valid(!jags::isBounded(node) && node->distribution()->name() == family);
      const auto& params = node->parents();
      valid(params[0]->isFixed() && params[0]->value(0)[0] == a);
      if (params.size() > 1) valid(params[1]->isFixed() && params[1]->value(0)[0] == b);
    };
    for (int j = gate; j < scale_node; ++j) fixed_prior(j, "dbern", .5);
    fixed_prior(scale_gate, "dbern", .5);
    if (split) fixed_prior(shape + 1, "dbern", .5);
    if (type != AveragePlan::FixedCorrelation) fixed_prior(shape, "dbeta", 1., 1.);
    if (type == AveragePlan::FreeCorrelation) fixed_prior(shape + 1, "dunif", -1., 1.);
    for (int j : {1, 2, scale_node}) {
      const auto* node = nodes[j];
      valid(node->lowerBound() && !node->upperBound() && node->lowerBound()->isFixed() && node->lowerLimit(0)[0] == 0.);
      if (j != scale_node)
        valid(node->parents().size() >= 3 && node->parents()[2]->isFixed() && node->parents()[2]->value(0)[0] == 1.);
    }
    for (int j = 0; j < p; j++) {
      valid(!jags::isBounded(nodes[3 + j]));
      prior.push_back(prec(3 + j, "dnorm"));
    }
    prior.push_back(prec(1, "dt"));
    prior.push_back(prec(2, "dt"));
    prior.push_back(prec(scale_node, "dnorm"));
    for (int j = first_z; j < static_cast<int>(nodes.size()); ++j)
      valid(!jags::isBounded(nodes[j]) && prec(j, "dnorm") == 1.);
    view = std::make_unique<GraphView>(nodes, graph, true);
    checked.assign(jags::nchain(view.get()), 0);
    stage.resize(Q);
    U.assign(Q, V(n));
    mult.assign(n, 1.);
    P.resize(n);
    offset.resize(n);
    for (int s = 0; s < Q; s++) {
      const auto& g = s < q ? group : group2;
      V owner(g.begin(), g.end());
      stage[s].initialize(owner.data(), n, s < q ? groups : parents);
    }
    if (varying_residual && split) {
      valid(spec.weight.size() == 6 && spec.mean.len == group.size() && spec.precision.len == group.size() &&
            spec.observed.size() == 2 * group.size() + 6);
      for (const auto& weights : spec.weight) valid(weights.len == 6);
      std::vector<Node*> sub{nodes[scale_node], nodes[shape], nodes[scale_gate]};
      sub.insert(sub.end(), nodes.begin() + first_z, nodes.end());
      component = std::make_unique<GraphView>(sub, graph, true);
    }
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Joint update of Gaussian mixture branches
  //'
  //' Composes the ordinary sampler with a conditional Gaussian sweep.
  //'
  //' @section Model and estimand of the mixture transition:
  //' Target the full mixture posterior. Conditional on membership in labels
  //' 1, 8 and 9, use independent fair location and variance gates, Gaussian
  //' slabs, a half-normal SD and one half-Cauchy slope in each regression
  //' for bias. Other labels keep their graph updates.
  //'
  //' @section Derivation:
  //' 1. Run `base` and, for split intercepts, `GaussianAverage::propose()`.
  //'    Stop the Gaussian sweep on selection labels.
  //' 2. A half-Cauchy of inverse squared scale `a` mixes positive normals
  //'    of precision \eqn{\lambda=a u} over \eqn{u\sim\chi^2_1}. For an active
  //'    slope \eqn{s}, multiplying by the normal kernel gives an exponential
  //'    of rate \eqn{(1+a s^2)/2}. For an absent slope draw `u` from its prior.
  //' 3. With more than five gates choose three uniformly without replacement
  //'    and hold the others. Enumerate the free patterns and variance masks
  //'    using `GaussianAverage::cells()`. Draw a cell and its coefficients.
  //' 4. Discard the mixing precisions. Update `scales()` and then `restore()`.
  //'    The final draw restores the conditional law of every eliminated effect.
  //'
  //' @section What must not change:
  //' Keep subset selection independent of the current gates. No graph update may intervene before restoration.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' RoBMA's `tests/testthat/test-gaussian-average.R` checks a shared factor in a six-switch draw.
  //' @noRd
  void update(unsigned int chain, RNG* rng) override try {
    base->update(chain, rng);
    int label = int(nodes[0]->value(chain)[0]);
    if (component) propose(chain, *rng, label);
    if (label != 1 && label < 8) return;
    RNG& r = *rng;
    V x(nodes.size());
    view->getValue(x, chain);
    refresh(chain);
    bool check = checked[chain] < 10;
    const double before = check ? finite(view->logLikelihood(chain)) : 0.;
    const double previous = check ? finite(full(x)) : 0.;
    // Each half-Cauchy is a half-normal with precision mixed by a chi-square(1).
    double lambda[2];
    for (int m = 0; m < 2; m++) {
      double a = prior[p + m];
      lambda[m] = a * (x[0] == m + 8 ? 2. * r.exponential() / (1. + a * sq(x[1 + m])) : sq(r.normal()));
    }
    // With many gates condition on all but a uniform random subset.
    // The subset is independent of the current indicator values.
    int vary = (1 << ngate) - 1, fixed = 0;
    if (ngate > 5) {
      vary = 0;
      for (int a = 0; a < 3;) {
        int j = 1 << int(ngate * r.uniform());
        if (!(vary & j)) {
          vary |= j;
          a++;
        }
      }
      for (int a = 0; a < ngate; a++)
        if (x[gate + a] && !(vary & (1 << a))) fixed |= 1 << a;
    }
    std::vector<Cell> all;
    std::vector<Pick> out;
    all.reserve((split ? 4u : 2u) << (ngate > 5 ? 3 : ngate));
    out.reserve(3 * all.capacity());
    for (int on = 0; on <= (split ? 3 : 1); on++) cells(all, x, on, vary, fixed, lambda);
    double logsum = choose(all, lambda, out);
    Pick a = draw(out, logsum, r);
    auto beta = coefficients(x, all[a.cell], a.branch, r);
    scales(x, beta, r);
    restore(x, beta, r);
    for (double value : x) finite(value);
    view->setValue(x, chain);
    if (check) {
      // A constant determinant from whitening cancels in this difference.
      const double after = finite(view->logLikelihood(chain));
      const double difference = (after - before) - (finite(full(x)) - previous);
      if (!(std::abs(difference) <= 1e-8 * (n + std::abs(before) + std::abs(after))))
        throw std::runtime_error("The declared Gaussian average likelihood differs from the model");
      ++checked[chain];
    }
  } catch (const std::domain_error& e) {
    // JAGS treats a domain error escaping a sampler as an internal fault.
    throw std::runtime_error(e.what());
  }
  void adaptOff() override { base->adaptOff(); }
  bool checkAdaptation() const override { return base->checkAdaptation(); }
  bool isAdaptive() const override { return base->isAdaptive(); }
  std::string name() const override { return base->name(); }
};
}  // namespace

jags::Sampler* follow_with_gaussian_average(std::unique_ptr<jags::Sampler> first, const AveragePlan& plan,
                                            const jags::Graph& graph) {
  return new GaussianAverage(std::move(first), plan, graph);
}

}  // namespace bt
