#ifndef BAYESTOOLS_ORBIT_H
#define BAYESTOOLS_ORBIT_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace bt {
namespace orbit_detail {

// See orbit_proposal() for the model and derivation.
inline double sigmoid(double x) {
  const double u = std::exp(-std::abs(x));
  return x < 0 ? u / (1. + u) : 1. / (1. + u);
}

// See orbit_proposal() for the model and derivation.
inline double log_sigmoid(double x) {
  return std::min(x, 0.) - std::log1p(std::exp(-std::abs(x)));
}

inline bool positive(double x) {
  return x > 0. && std::isfinite(x);
}

// Marsaglia-Tsang for shape >= 1. For a smaller shape k, multiply a
// Gamma(k+1, 1) by U^(1/k) in log space. No draw is rounded up to a
// positive floor: a nonrepresentable proposed amount fails the state test.
// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Unit-rate Gamma draws on the log scale
//'
//' Draws amounts and Beta ratios for `orbit_proposal()`.
//'
//' @section Model and estimand of a log amount:
//' For `shape` \eqn{k>0}, draw \eqn{\log X} where \eqn{X} has density
//' \eqn{x^{k-1}e^{-x}/\Gamma(k)} for \eqn{x>0}.
//'
//' @section Derivation:
//' 1. Use \eqn{h=k} for \eqn{k\ge1} and \eqn{h=k+1} otherwise. In the
//'    Marsaglia and Tsang rejection sampler let \eqn{d=h-1/3},
//'    \eqn{v=1+z/(3\sqrt d)>0}, \eqn{t=3\log v} and \eqn{x=dv^3}.
//'    The Jacobian \eqn{\sqrt d\,v^2} gives transformed Gamma density
//'    \eqn{d^{h-1/2}\exp[d(t-e^t)]/\Gamma(h)}.
//' 2. Divide by the standard normal density and normalize the ratio
//'    by its value at zero. The log ratio is `threshold`
//'    \deqn{z^2/2+d(t-e^t+1).}
//'    Its derivative in \eqn{v} is \eqn{-3d(v-1)^3/v}, so zero in \eqn{z}
//'    is the maximum. Accept if minus an independent unit exponential
//'    is below this bound. The accepted log amount is \eqn{\log d+t}.
//' 3. For \eqn{k<1} multiply by an independent \eqn{\mathrm{Beta}(k,1)}
//'    variable \eqn{U^{1/k}}. Gamma splitting gives shape \eqn{k}, hence
//'    subtract one unit exponential divided by \eqn{k} on the log scale.
//'
//' @section What must not change:
//' Reject nonpositive cube roots. Exhausting the attempts signals
//' failure without putting mass at a positive floor.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-orbit.R`
//'
//' @param shape Gamma shape.
//' @param rng Source of independent normal and exponential draws.
//' @return A log amount or a nonfinite failure signal.
//' @name log_gamma
//' @noRd
template<class RNG>
double log_gamma(double shape, RNG& rng) {
  const double d = (shape < 1. ? shape + 1. : shape) - 1./3.;
  const double scale = 1. / (3. * std::sqrt(d));
  for (int attempt = 0; attempt < 1024; ++attempt) {
    const double z = rng.normal();
    if (!(scale * z > -1.)) continue;
    const double t = 3. * std::log1p(scale * z);
    const double threshold = .5 * z*z + d * (t - std::expm1(t));
    if (-rng.exponential() <= threshold) {
      return std::log(d) + t - (shape < 1. ? rng.exponential() / shape : 0.);
    }
  }
  return std::numeric_limits<double>::quiet_NaN();
}

struct Totals {
  double open = 0., closed = 0.;
};

// See orbit_proposal() for the model and derivation.
inline bool summarize(const std::vector<double>& x, const std::vector<int>& flags, Totals& sums) {
  if (!(x[0] > 0. && x[0] < 1.)) return false;
  double total = 0.;
  for (std::size_t j = 0; j < flags.size(); ++j) {
    const double amount = x[j+1];
    if (!positive(amount)) return false;
    total += amount;
    if (flags[j]) sums.open += amount;
    else sums.closed += amount;
  }
  if (!positive(total)) return false;
  if (!sums.open) return true;
  return positive((x[0] / (1.-x[0])) * (sums.open / total));
}

// W = S*r/(1-r) and theta = logit(S), where S is the open fraction.
// Given W the Jacobians change both beta powers to their shape parameters.
// Writing the four terms as log probabilities avoids cancellation for
// nearly empty open or closed sets.
struct Share {
  double a, b, included, excluded, log_w;

  // See orbit_proposal() for the model and derivation.
  double density(double theta) const {
    const double log_s = log_sigmoid(theta);
    const double logit_r = log_w - log_s;
    return included * log_s + excluded * log_sigmoid(-theta) +
           a * log_sigmoid(logit_r) + b * log_sigmoid(-logit_r);
  }

  // See orbit_proposal() for the model and derivation.
  double width() const {
    // At the mode, u = exp(theta) solves
    // excluded*u^2 - B*u - C = 0. Rationalize the positive root
    // whenever B is negative. The width depends only on the invariant.
    const double p = sigmoid(log_w);
    const double B = (included - a) * (1.-p) + (included + b - excluded) * p;
    const double C = (included + b) * p;
    const double root = std::hypot(B, 2. * std::sqrt(excluded) * std::sqrt(C));
    const double u = B < 0. ? 2.*C/(root-B) : (root+B)/(2.*excluded);
    if (!positive(u)) return 1.;
    const double x = std::log(u);
    const double y = log_w - log_sigmoid(x);
    const double closed = sigmoid(-x);
    const double curvature = excluded * sigmoid(x) +
      (a+b) * sigmoid(y) * sigmoid(-y) * closed * closed;
    const double w = 2./std::sqrt(curvature);
    return positive(w) ? w : 1.;
  }

  // A candidate in the doubled interval must be able to regenerate
  // the expansion from the opposite direction. Walk its ancestor
  // intervals back to the original width (Neal's doubling test).
  // See orbit_proposal() for the model and derivation.
  bool reachable(double from, double to, double threshold,
                 double left, double right, int expansions) const {
    bool distinct = false;
    for (int i = 0; i < expansions; ++i) {
      const double mid = left + .5 * (right-left);
      distinct = distinct || ((from < mid) != (to < mid));
      if (to < mid) right = mid;
      else left = mid;
      if (distinct && density(left) <= threshold && density(right) <= threshold) return false;
    }
    return true;
  }

  // See orbit_proposal() for the model and derivation.
  template<class RNG>
  double step(double from, double width, RNG& rng) const {
    const double threshold = density(from) - rng.exponential();
    if (!std::isfinite(threshold)) return from;
    double left = from - width * rng.uniform();
    double right = left + width;
    int count = 0;
    while (count < 30 && (density(left) > threshold || density(right) > threshold)) {
      const double span = right - left;
      if (rng.uniform() < .5) left -= span;
      else right += span;
      ++count;
    }
    if (!std::isfinite(right-left)) return from;
    double lo = left, hi = right;
    for (int i = 0; i < 200 && lo < hi; ++i) {
      const double candidate = lo + rng.uniform() * (hi-lo);
      if (density(candidate) > threshold && reachable(from, candidate, threshold, left, right, count)) {
        return candidate;
      }
      if (candidate < from) lo = candidate;
      else hi = candidate;
      if (from <= lo || from >= hi) break;
    }
    return from;
  }

  // See orbit_proposal() for the model and derivation.
  template<class RNG>
  double propose(double current, double total_shape, RNG& rng) const {
    if (a == total_shape) {
      // S'/(1-S') = W/(1+W) * Y/X for independent unit-rate
      // Y ~ Gamma(included+b) and X ~ Gamma(excluded).
      const double y = log_gamma(included+b, rng);
      const double x = log_gamma(excluded, rng);
      return log_sigmoid(log_w) + y - x;
    }
    const double w = width();
    for (int i = 0; i < 3; ++i) current = step(current, w, rng);
    return current;
  }
};

} // namespace orbit_detail

// One proposal conditional on the gate configuration. x[0] is the full
// R-squared, x[j+1] an independent unit-rate Gamma amount. The open
// proportions and W are invariant. The caller still evaluates the full
// likelihood ratio, since other children may read individual amounts.
// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Reversible proposal at fixed active variance
//'
//' Updates the coordinates declared by `bt_r2_orbit()` for the JAGS sampler.
//'
//' @section Model and estimand of the R-squared orbit:
//' Condition on the gates and all other coordinates. Let \eqn{r} be
//' \eqn{\mathrm{Beta}(a,b)}, independent of amounts \eqn{X_j} with independent
//' \eqn{\mathrm{Gamma}(\alpha_j,1)} priors. For likelihood \eqn{L(y\mid r,X)}
//' the posterior is proportional to the product of these priors and \eqn{L}.
//' Preserve the relative open amounts and
//' \deqn{W=S\,r/(1-r),\qquad S=\sum_{j\ \mathrm{open}}X_j/T,\qquad T=\sum_j X_j.}
//' The proposal must be reversible under the prior so the full likelihood
//' ratio suffices for posterior invariance.
//'
//' @section Derivation:
//' 1. Let \eqn{I,E} be sums of open and closed shapes (`included`, `excluded`).
//'    By the Gamma partition in `bt_program()`, \eqn{T} has unit-rate Gamma
//'    shape \eqn{I+E}, \eqn{S} has Beta shapes \eqn{I,E} when both are positive,
//'    and each group's proportions are Dirichlet with its own shapes.
//'    These four variables are independent.
//' 2. Set \eqn{\theta=\mathrm{logit}(S)} and \eqn{w=\log W} (`log_w`).
//'    Then \eqn{\mathrm{logit}(r)=w-\log S}. The triangular inverse
//'    Jacobian is \eqn{r(1-r)S(1-S)}, so the joint density in \eqn{w,\theta} is
//'    \deqn{\frac{S^I(1-S)^E r^a(1-r)^b}{\mathrm B(I,E)\mathrm B(a,b)}.}
//'    `density` keeps the log terms varying with \eqn{\theta} at fixed \eqn{w}.
//' 3. Put \eqn{p=W/(1+W)}, \eqn{u=e^\theta}, so \eqn{r=p(1+u)/(p+u)}.
//'    When \eqn{a=I+E}, multiplying by \eqn{d\theta/du=1/u} gives a density
//'    proportional to \eqn{u^{I+b-1}/(p+u)^{I+b+E}}. Thus \eqn{u/p} has
//'    the Beta prime law of \eqn{Y/X} for independent unit-rate Gammas
//'    of shapes \eqn{I+b,E}. `propose` returns \eqn{\log p+\log Y-\log X}.
//' 4. Otherwise the derivative of the conditional log density is
//'    \eqn{[I-a+(a+b)r](1-S)-ES}. Its zero solves
//'    \deqn{Eu^2-Bu-C=0,\quad B=(I-a)(1-p)+(I+b-E)p,\quad C=(I+b)p.}
//'    `width` uses the positive root, rationalized for negative \eqn{B}.
//'    Substituting the mode into minus the second derivative gives
//'    \eqn{ES+(a+b)r(1-r)(1-S)^2}. Twice its inverse square root (fallback
//'    one) depends only on the invariant and the shapes.
//' 5. `step` subtracts a unit exponential from the log density for a
//'    uniform slice height. Double a randomly aligned interval on a random
//'    side up to 30 times. Neal's doubling test (`reachable`) rejects a
//'    candidate whose reverse expansion would stop earlier. Shrink on
//'    the rejected side, staying put after 200 attempts. Matching the
//'    alignment, expansion and rejected draws in reverse gives the same
//'    probability on the slice. Three repetitions of this same reversible
//'    transition remain reversible.
//' 6. Use `log_gamma()` to draw a new `log_total` and independent
//'    amounts to normalize within the closed group. Scale
//'    open amounts by \eqn{T'S'/\sum_{\mathrm{open}}X_j} (`open_shift` in
//'    logs) and closed proportions by \eqn{T'(1-S')}. Recover \eqn{r'} from
//'    step 2. With no closed amounts only \eqn{T} changes. With no open
//'    amounts redraw all priors, using a Gamma ratio for \eqn{r}.
//' 7. These independent refreshes and the conditional move balance under
//'    the prior. Hence the caller accepts with
//'    \eqn{\min(1,L(y\mid r',X')/L(y\mid r,X))}.
//'
//' @section What must not change:
//' Other likelihood terms may see individual amounts. Retain the full
//' likelihood check and skip proposals outside the representable interior.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-orbit.R`
//' * `maths/checks/covariance-orbit.wl`
//'
//' @param x Full fraction followed by Gamma amounts, updated in place.
//' @param open Active flags in amount order.
//' @param a,b,alpha Beta and Gamma shapes.
//' @param rng Random number source.
//' @return Whether a valid proposal replaced the buffer.
//' @name orbit_proposal
//' @noRd
template<class RNG>
bool orbit_proposal(std::vector<double>& x, const std::vector<int>& open,
                    double a, double b, const std::vector<double>& alpha, RNG& rng) {
  using namespace orbit_detail;
  const std::size_t k = alpha.size();
  if (k < 2 || open.size() != k || x.size() != k+1 || !positive(a) || !positive(b)) return false;
  Totals shape;
  double total_shape = 0.;
  for (std::size_t j = 0; j < k; ++j) {
    if (!positive(alpha[j]) || (open[j] != 0 && open[j] != 1)) return false;
    total_shape += alpha[j];
    if (open[j]) shape.open += alpha[j];
    else shape.closed += alpha[j];
  }
  Totals old;
  if (!positive(total_shape) || !summarize(x, open, old)) return false;
  std::vector<double> next(k+1);
  if (!shape.open) {
    const double r = log_gamma(a, rng);
    next[0] = sigmoid(r - log_gamma(b, rng));
    for (std::size_t j = 0; j < k; ++j) next[j+1] = std::exp(log_gamma(alpha[j], rng));
  } else {
    const double log_total = log_gamma(total_shape, rng);
    const double log_open = std::log(old.open);
    double open_shift = log_total - log_open;
    next[0] = x[0];
    if (shape.closed) {
      const double theta = log_open - std::log(old.closed);
      const double log_w = log_sigmoid(theta) + std::log(x[0]) - std::log1p(-x[0]);
      const Share conditional{a, b, shape.open, shape.closed, log_w};
      const double candidate = conditional.propose(theta, total_shape, rng);
      if (!std::isfinite(candidate)) return false;
      const double log_s = log_sigmoid(candidate);
      next[0] = sigmoid(log_w - log_s);
      open_shift += log_s;

      // Normalize only the closed coordinates. Store their logs in the
      // candidate buffer until the new total and closed share are known.
      double largest = -std::numeric_limits<double>::infinity();
      for (std::size_t j = 0; j < k; ++j) if (!open[j]) {
        next[j+1] = log_gamma(alpha[j], rng);
        if (!std::isfinite(next[j+1])) return false;
        largest = std::max(largest, next[j+1]);
      }
      double sum = 0.;
      for (std::size_t j = 0; j < k; ++j) if (!open[j]) sum += std::exp(next[j+1] - largest);
      const double closed_shift = log_total + log_sigmoid(-candidate) - std::log(sum);
      for (std::size_t j = 0; j < k; ++j) if (!open[j]) {
        next[j+1] = std::exp((next[j+1] - largest) + closed_shift);
      }
    }
    for (std::size_t j = 0; j < k; ++j) if (open[j]) {
      next[j+1] = std::exp(std::log(x[j+1]) + open_shift);
    }
  }
  Totals checked;
  if (!summarize(next, open, checked)) return false;
  x.swap(next);
  return true;
}

} // namespace bt
#endif
