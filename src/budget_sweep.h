#ifndef BAYESTOOLS_BUDGET_SWEEP_H
#define BAYESTOOLS_BUDGET_SWEEP_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

// See log_parts() for the variance budget and update_fixed() for the gate move.
namespace bt {
namespace budget {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kLogTwoPi = 1.837877066409345483560659472811;

// See budget::conditional() for the log density in log length.
struct Radial {
  double shape = 1., half = 0., half_power = 0., rest = 0., rest_power = 0., tail = 0.;
  double used = 0., used_power = 0., tail_at = 1.;   // open units under redistribution
  double level = 0., linear = 0., curvature = 0.;

  // See budget::conditional() for the value and two derivatives.
  void eval(double y, double& g, double& d1, double& d2) const {
    const double f = std::exp(2.*y);
    g = level + 2.*shape*y;
    d1 = 2.*shape;
    d2 = 0.;
    const auto add = [&](double power, double at) {
      if (power == 0.) return;
      if (at > 0.) {
        const double share = f/(at + f);
        g += power*std::log(at + f);
        d1 += 2.*power*share;
        d2 += 4.*power*share*(1. - share);
      } else {
        g += 2.*power*y;
        d1 += 2.*power;
      }
    };
    add(half_power, half);
    add(rest_power, rest);
    add(used_power, used);
    add(tail, tail_at);
    if (curvature > 0. || linear != 0.) {
      const double R = std::exp(y);
      g += linear*R - .5*curvature*f;
      d1 += linear*R - curvature*f;
      d2 += linear*R - 2.*curvature*f;
    }
  }
  // See budget::conditional() for the log density.
  double operator()(double y) const {
    double g, d1, d2;
    eval(y, g, d1, d2);
    return g;
  }
  // See Envelope::build() for the lower prior slope.
  double lower_slope() const {
    return 2.*(shape + (half > 0. ? 0. : half_power) + (rest > 0. ? 0. : rest_power) + (used > 0. ? 0. : used_power));
  }
  // See Envelope::build() for the upper prior slope.
  double upper_slope() const { return 2.*(shape + half_power + rest_power + used_power + tail); }
};

// Knot spacing parameter for Envelope::build().
constexpr double kResolution = .4;

// See Envelope::build() for the proposal and correction.
struct Envelope {
  std::vector<double> y, g, mass;
  double left = 1., right = -1., top = 0., log_mass = -kInf;

  // See Envelope::build() for the segment integral.
  static double segment(double width, double from, double to) {
    const double d = to - from;
    return width*std::exp(from)*(std::abs(d) < 1e-8 ? 1. + .5*d : std::expm1(d)/d);
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Piecewise exponential proposal for a length
  //'
  //' Builds the independence proposal used by `refresh()` and `refresh_half()`.
  //'
  //' @section Model and estimand of the length proposal:
  //' For the log target \eqn{G(y)} of `budget::conditional()`, preserve
  //' \eqn{e^{G(y)}/\int e^{G(v)}\,dv}. Approximate its log by chords with
  //' exponential tails. This is a Metropolis proposal. No upper bound on
  //' the target is needed.
  //'
  //' @section Derivation:
  //' 1. Choose knots using target scales and local curvature. Subtract the
  //'    highest log value `top` and floor the knot heights at \eqn{-600}.
  //'    Write \eqn{H} for the linear interpolant plus `top`. Extend it
  //'    with slopes `left` positive and `right` negative. Prior slopes at
  //'    minus infinity include only zero offsets and at plus infinity all
  //'    powers. A Gaussian upper tail uses the endpoint derivative.
  //' 2. A segment of width \eqn{w} starting at shifted height \eqn{h} with
  //'    rise \eqn{d} integrates to \eqn{w e^h(e^d-1)/d}. A tail integrates to
  //'    its endpoint density divided by the absolute slope. Thus `log_mass`
  //'    is `top` plus the log sum. Select by cumulative mass and invert at
  //'    fraction \eqn{u} within the segment to get distance
  //'    \deqn{w\log(1+u(e^d-1))/d.}
  //'    For \eqn{|d|<10^{-8}} use \eqn{1+d/2} in the integral and the flat
  //'    limit \eqn{wu} in the inverse. Invert tails by log probabilities.
  //' 3. For proposal \eqn{z}, accept with probability
  //'    \deqn{\min\{1,\exp[G(z)-H(z)-G(y)+H(y)]\}.}
  //'    This makes the forward and reverse probability flows equal for the
  //'    ideal proposal. Rejection retains \eqn{y}.
  //'
  //' @section What must not change:
  //' Use the same shifted heights and tails for drawing and scoring.
  //' Only a within-proposal ratio cancels the normalizer.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-gaussian-sampler.R`
  //' * `tests/testthat/test-maths-budget-gates.R`
  //' @noRd
  void build(const Radial& target) {
    y.clear();
    g.clear();
    const double lengths[4] = {target.half_power != 0. ? target.half : 0., target.rest, 1.,
                               target.used_power != 0. ? target.used : 0.};
    double lo = 0., hi = 0.;
    for (double at : lengths) if (at > 0.) {
      const double mid = .5*std::log(at);
      lo = std::min(lo, mid);
      hi = std::max(hi, mid);
    }
    double peak_lo = kInf, peak_hi = kInf;
    if (target.curvature > 0.) {
      const double sd = 1./std::sqrt(target.curvature), mean = target.linear/target.curvature;
      const double reach = mean > 0. ? mean + 7.*sd : std::min(7.*sd, target.linear < 0. ? 25./-target.linear : kInf);
      hi = std::log(reach);
      lo = std::min(std::min(lo, hi - 3.), std::log(sd));
      if (mean > 7.*sd) peak_lo = std::log(mean - 7.*sd);
      peak_hi = hi;
    }
    lo -= 4.;
    if (!(peak_hi < kInf)) hi += 4.;
    double g0, d1, d2;
    // A concentrated prior can have its mode outside this range.
    for (int i = 0; i < 100; ++i, lo -= 1.) {
      target.eval(lo, g0, d1, d2);
      if (d1 > 0.) break;
    }
    for (int i = 0; i < 100; ++i, hi += .5) {
      target.eval(hi, g0, d1, d2);
      if (d1 < 0.) break;
    }
    if (!(std::isfinite(lo) && std::isfinite(hi) && hi > lo)) throw std::domain_error("Invalid variance scale.");
    // Reference height for the resolution: spend knots where the mass is.
    double reference = -kInf;
    const double mean = target.curvature > 0. ? target.linear/target.curvature : 0.;
    if (mean > 0.) reference = std::max(reference, target(std::log(mean)));
    for (double at : lengths) if (at > 0. && .5*std::log(at) < hi) reference = std::max(reference, target(.5*std::log(at)));
    reference = std::max(reference, target(hi - 1.));
    double at = lo;
    target.eval(at, g0, d1, d2);
    left = std::min(d1, target.lower_slope());
    y.push_back(at);
    g.push_back(g0);
    // The chord of a segment of width h misses the curve by h^2 |g''| / 8.
    double step = .8;
    for (int i = 0; i < 4000 && at < hi; ++i) {
      const double depth = std::max(0., reference - g0 - 2.), budget = kResolution*(1. + depth*depth);
      step = std::min(std::min(.8, 2.*step), std::sqrt(budget/std::max(std::abs(d2), 1e-3)));
      double next, next_g, next_d1, next_d2;
      for (int halving = 0; ; ++halving) {
        next = std::min(at + step, hi);
        if (at < peak_lo && next > peak_lo) next = peak_lo;
        target.eval(next, next_g, next_d1, next_d2);
        const double width = next - at;
        if (halving == 12 || width*width*std::abs(next_d2) <= 2.*budget) break;
        step = .5*width;
      }
      if (!(next > at)) break;
      at = next;
      g0 = next_g;
      d1 = next_d1;
      d2 = next_d2;
      y.push_back(at);
      g.push_back(g0);
      reference = std::max(reference, g0);
    }
    right = target.curvature > 0. ? d1 : std::max(d1, target.upper_slope());
    if (!(left > 0. && right < 0.)) throw std::domain_error("Undefined variance density.");
    normalize();
  }

  // See Envelope::build() for the proposal normalizer.
  void normalize() {
    const std::size_t k = y.size();
    top = *std::max_element(g.begin(), g.end());
    if (!std::isfinite(top)) throw std::domain_error("Undefined variance density.");
    for (double& v : g) v = std::max(v - top, -600.);
    mass.resize(k + 1);
    mass[0] = std::exp(g[0])/left;
    for (std::size_t i = 1; i < k; ++i) mass[i] = mass[i-1] + segment(y[i] - y[i-1], g[i-1], g[i]);
    mass[k] = mass[k-1] - std::exp(g[k-1])/right;
    log_mass = top + std::log(mass[k]);
  }

  // See Envelope::build() for the unnormalized log proposal.
  double operator()(double at) const {
    const std::size_t k = y.size();
    if (at <= y[0]) return top + g[0] + left*(at - y[0]);
    if (at >= y[k-1]) return top + g[k-1] + right*(at - y[k-1]);
    const std::size_t i = std::upper_bound(y.begin(), y.end(), at) - y.begin();
    return top + g[i-1] + (g[i] - g[i-1])*(at - y[i-1])/(y[i] - y[i-1]);
  }

  // See Envelope::build() for inversion of segment masses.
  template<class RNG>
  double draw(RNG& rng) const {
    const std::size_t k = y.size();
    const double u = rng.uniform()*mass[k];
    const std::size_t i = std::lower_bound(mass.begin(), mass.end(), u) - mass.begin();
    if (i == 0) return y[0] + std::log(u/mass[0])/left;
    if (i >= k) return y[k-1] + std::log((mass[k] - u)/(mass[k] - mass[k-1]))/right;
    const double share = (u - mass[i-1])/(mass[i] - mass[i-1]), d = g[i] - g[i-1], w = y[i] - y[i-1];
    if (std::abs(d) < 1e-8) return y[i-1] + share*w;
    return y[i-1] + w*std::log1p(share*std::expm1(d))/d;
  }
};

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Gaussian integral along a ray
//'
//' Computes the radial integral in `Directions::prepare()`.
//'
//' @section Model and estimand of the half-line moment:
//' For integer \eqn{k\ge0} and real \eqn{t}, return \eqn{\log J_k(t)} where
//' \deqn{J_k(t)=\int_0^\infty x^k\exp(tx-x^2/2)\,dx.}
//'
//' @section Derivation:
//' 1. Completing the square gives \eqn{J_0=e^{t^2/2}\sqrt{2\pi}\Phi(t)}.
//'    Integration by parts gives \eqn{J_1=1+tJ_0} and
//'    \eqn{J_{j+1}=tJ_j+jJ_{j-1}} for \eqn{j\ge1}. For \eqn{t>-1/2},
//'    `a` and `b` carry successive moments divided by \eqn{e^{t^2/2}}.
//' 2. For more negative shifts avoid subtraction. With \eqn{R_j=J_j/J_{j-1}}
//'    the recurrence gives \eqn{R_j=j/(R_{j+1}-t)}. Seed the backward
//'    recursion by equating adjacent ratios at `start` and taking the
//'    positive root. Since \eqn{J_0=1/(R_1-t)}, return
//'    \deqn{\sum_{j=1}^k\log R_j-\log(R_1-t).}
//'
//' @section What must not change:
//' The endpoint at zero contributes the one in \eqn{J_1}. The finite
//' backward recursion approximates the ratios.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-gaussian-sampler.R`
//' * `tests/testthat/test-maths-budget-gates.R`
//' @noRd
inline double log_half_moment(int k, double t) {
  if (t > -.5) {
    double a = std::sqrt(2.*3.14159265358979323846)*.5*std::erfc(-t/std::sqrt(2.));
    const double phi = std::exp(-.5*t*t);
    if (k == 0) return .5*t*t + std::log(a);
    double b = phi + t*a;
    for (int j = 1; j < k; ++j) {
      const double c = t*b + j*a;
      a = b;
      b = c;
    }
    return .5*t*t + std::log(b);
  }
  // Backward recursion of the ratios J_k / J_(k-1): all terms are positive.
  // Their number for full accuracy falls with the square of t.
  const int start = k + 30 + static_cast<int>(100./(t*t));
  double ratio = .5*(t + std::sqrt(t*t + 4.*start));
  double answer = 0.;
  for (int j = start; j >= 1; --j) {
    ratio = j/(ratio - t);
    if (j <= k) answer += std::log(ratio);
  }
  return answer - std::log(ratio - t);
}

struct Unit {
  double alpha = 1.;
  bool fixed = false, random = false;   // which halves exist
  double c = 1., d = 1.;                // Beta shapes of a split unit
  std::vector<std::size_t> columns;     // columns of the linear predictor
  std::vector<double> map;              // columns by q, column major: beta/sd = map delta
  std::vector<std::size_t> random_columns;   // of normal coefficients whose variance is the random half
  // See log_parts() for units with two existing halves.
  bool split() const { return fixed && random; }
};

struct Prior {
  double a = 1., b = 1., total_shape = 0.;
  bool redistribute = false;      // closed parts leave their shares to the open ones
  std::vector<Unit> units;
};

// Current values. 'f' and 'h' are the fixed and random halves; a half that
// does not exist is zero. 'delta' has length sqrt(f) when its gate is open.
struct State {
  std::vector<double> f, h;
  std::vector<std::vector<double>> delta;
  std::vector<int> open;          // fixed half in the linear predictor
  std::vector<int> random_open;   // random half in the likelihood
};

// See log_parts() for the units included in the signal total.
inline bool in_use(const State& s, std::size_t j) { return s.open[j] || s.random_open[j]; }

// See log_parts() for the three definitions of a split unit's amount.
inline double amount(const Prior& prior, const State& s, std::size_t j) {
  if (prior.redistribute && prior.units[j].split() && !s.open[j] != !s.random_open[j]) return s.open[j] ? s.f[j] : s.h[j];
  return s.f[j] + s.h[j];
}

// See log_parts() for the sum over units with an open half.
inline double open_total(const Prior& prior, const State& s) {
  double answer = 0.;
  for (std::size_t j = 0; j < prior.units.size(); ++j) if (in_use(s, j)) answer += amount(prior, s, j);
  return answer;
}

// The Gaussian likelihood of e = beta/sd: exp(e'g - e'P e / 2).
struct Quadratic {
  std::size_t p = 0;
  std::vector<double> P, g, e;
};

struct Counts {
  long proposed = 0, accepted = 0;
};

constexpr std::size_t kCandidates = 4;
constexpr double kUniform = .2;

struct Workspace {
  Envelope closed, open[kCandidates];
  Radial radial[kCandidates];
  std::vector<double> Pt, pull, block, ridge, lower, mean, direction[kCandidates];
  double y[kCandidates + 1], weight[kCandidates + 1];
};

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Conditional log length of one variance part
//'
//' Supplies the prior terms and their derivatives for a proposed gate state.
//'
//' @section Model and estimand of a log length:
//' Fix all other parts and gates. For the proposed `open` status of this
//' part \eqn{x=f} or \eqn{h}, evaluate the density in \eqn{y=\log\sqrt{x}}
//' from `log_parts()`, optionally multiplied by the likelihood along a
//' fixed direction in `update_fixed()`. Keep relative mass between gates.
//'
//' @section Derivation:
//' 1. Since \eqn{dx/dy=2x}, the density in log variance needs just a common
//'    factor two. For an unsplit unit `shape` is \eqn{\alpha_j}. For a split
//'    start with \eqn{c_j} or \eqn{d_j} and `half` equal to the partner
//'    \eqn{h_*}. The denominator gives `half_power` \eqn{=-c_j-d_j}.
//' 2. The unit contributes \eqn{v_j^{\alpha_j}}. If \eqn{v_j=x+h_*},
//'    add \eqn{\alpha_j} to `half_power`. For a sole open half under
//'    redistribution, add it to `shape` if this part is open. Otherwise
//'    \eqn{v_j=h_*} and the unit power and both totals enter `level`.
//' 3. Write the remaining factors as \eqn{V^{-A}U^a(1+U)^{-a-b}}.
//'    For removal or no open units combine the powers in `rest_power`. Otherwise
//'    `rest` offsets \eqn{V}, `used` offsets a varying \eqn{U}, and
//'    `tail_at` offsets \eqn{1+U}. Put fixed factors in `level`.
//' 4. Thus `Radial::eval()` adds terms with powers \eqn{p} and offsets \eqn{z}
//'    to `level` and \eqn{2\,\mathrm{shape}\,y}. For \eqn{s=x/(z+x)},
//'    \deqn{p\log(z+x)\quad\Rightarrow\quad 2ps,\quad 4ps(1-s).}
//'    The likelihood term \eqn{\ell e^y-Cx/2} has derivatives
//'    \eqn{\ell e^y-Cx} and \eqn{\ell e^y-2Cx}.
//'
//' @section What must not change:
//' A closed part can still change the full latent total if all gates are
//' closed. A constant in length can vary with the gate.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-gaussian-sampler.R`
//' * `tests/testthat/test-maths-budget-gates.R`
//' * `maths/checks/budget-parts.wl`
//' @noRd
inline Radial conditional(const Prior& prior, const State& s, std::size_t j, bool fixed, bool open) {
  const Unit& unit = prior.units[j];
  const bool other = unit.split() && (fixed ? s.random_open[j] : s.open[j]);
  Radial r;
  double rest = 0., used = 0.;
  for (std::size_t i = 0; i < prior.units.size(); ++i) if (i != j) {
    const double v = amount(prior, s, i);
    rest += v;
    if (in_use(s, i)) used += v;
  }
  r.tail = -(prior.a + prior.b);
  if (!unit.split()) {
    r.shape = unit.alpha;
  } else {
    r.shape = fixed ? unit.c : unit.d;
    r.half = fixed ? s.h[j] : s.f[j];
    if (prior.redistribute && open != other) {
      r.half_power = -(unit.c + unit.d);
      if (open) {
        r.shape += unit.alpha;
      } else {
        // The other half has the amount of the unit.
        const double total = used + r.half;
        r.level = unit.alpha*std::log(r.half) - prior.total_shape*std::log(rest + r.half) + prior.a*std::log(total) + r.tail*std::log1p(total);
        r.tail = 0.;
        return r;
      }
    } else {
      r.half_power = unit.alpha - unit.c - unit.d;
      rest += r.half;
      if (open) used += r.half;
    }
  }
  r.rest = rest;
  r.rest_power = prior.a - prior.total_shape;
  r.tail_at = 1. + rest;
  if (!prior.redistribute) return r;
  if (open) {
    r.rest_power = -prior.total_shape;
    r.used = used;
    r.used_power = prior.a;
    r.tail_at = 1. + used;
  } else if (used > 0.) {
    r.rest_power = -prior.total_shape;
    r.level = prior.a*std::log(used) + r.tail*std::log1p(used);
    r.tail = 0.;
  }
  return r;
}

// See Envelope::build() for the independence acceptance ratio.
template<class RNG>
double refresh(const Radial& target, const Envelope& envelope, double y, RNG& rng, Counts& counts) {
  const double proposal = envelope.draw(rng);
  ++counts.proposed;
  if (!(std::log(rng.uniform()) < target(proposal) - envelope(proposal) - target(y) + envelope(y))) return y;
  ++counts.accepted;
  return proposal;
}

// See Directions::prepare() for the direction proposal.
struct Directions {
  std::size_t q;
  double log_total = 0.;

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Proposal density for a vector direction
  //'
  //' Constructs the proposal and its normalizer for `update_fixed()`.
  //'
  //' @section Model and estimand of the proposed direction:
  //' The target measure for a prior direction is uniform probability on
  //' the unit sphere in \eqn{q} dimensions. Find the density relative to it
  //' of a mixture of uniform directions (weight `kUniform`) and normalized
  //' Gaussian draws with precision \eqn{H=\mathrm{Pt}+\rho I} and mean
  //' \eqn{H^{-1}b}, where \eqn{b} is `pull` and \eqn{\rho} is `ridge`.
  //'
  //' @section Derivation:
  //' 1. Write \eqn{H=LL^\top}. `mean` is \eqn{L^{-1}b}. Apply `back`
  //'    to its sum with standard normal noise to obtain a Gaussian draw.
  //'    Completing the square gives `log_total`, the log integral of
  //'    \eqn{\exp(b^\top x-x^\top Hx/2)}, as
  //'    \deqn{\log Z=\tfrac q2\log(2\pi)-\sum_i\log L_{ii}+\tfrac12\|L^{-1}b\|^2.}
  //' 2. For squared radius \eqn{f} the polar volume element is proportional
  //'    to \eqn{f^{q/2}d\log f\,d\mu(u)}. Subtract \eqn{q/2} from `shape`
  //'    to differentiate the log Cartesian prior in \eqn{f}. Match `slope`
  //'    to \eqn{-\rho/2} at `square` \eqn{=\|H^{-1}b\|^2+\mathrm{tr}(H^{-1})},
  //'    iterating with a lower bound to keep the proposal proper.
  //' 3. Put \eqn{C=u^\top Hu}, \eqn{t=b^\top u/\sqrt C}. Integrating radius
  //'    \eqn{R} with Jacobian \eqn{R^{q-1}} and substituting \eqn{x=R\sqrt C}
  //'    gives the Gaussian direction density using `log_half_moment()`,
  //'    \deqn{D_N(u)=\frac{2\pi^{q/2}}{\Gamma(q/2)Z C^{q/2}}J_{q-1}(t).}
  //'    Return the log of \eqn{w+(1-w)D_N(u)} for \eqn{w} equal to `kUniform`.
  //'
  //' @section What must not change:
  //' The surface area converts to uniform probability. The ridge belongs
  //' only to the proposal, including when design columns are dependent.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-gaussian-sampler.R`
  //' * `tests/testthat/test-maths-budget-gates.R`
  //' * `tests/testthat/test-r2-sampler.R`
  //' @noRd
  void prepare(const Radial& base, Workspace& w) {
    double ridge = 0., least = 0.;
    double size = 0.;
    for (std::size_t c = 0; c < q; ++c) size = std::max(size, w.Pt[c + q*c]);
    if (!factorize(0., 1e-10*size, w)) {
      ridge = least = std::max(q/base.tail_at, 1e-10*size);
    }
    for (int step = 0; step < 4; ++step) {
      if ((step > 0 || least > 0.) && !factorize(ridge, 0., w)) throw std::domain_error("Unresolved precision of a budget term.");
      w.mean = w.pull;
      double log_det = 0., fit = 0.;
      for (std::size_t c = 0; c < q; ++c) {
        log_det += std::log(w.lower[c + q*c]);
        for (std::size_t d = 0; d < c; ++d) w.mean[c] -= w.lower[c + q*d]*w.mean[d];
        w.mean[c] /= w.lower[c + q*c];
        fit += w.mean[c]*w.mean[c];
      }
      log_total = .5*q*kLogTwoPi - log_det + .5*fit;
      if (step == 3) break;
      // E|x|^2 = |mean|^2 + trace of the covariance
      std::vector<double> v = w.mean;
      back(w, v);
      double square = 0.;
      for (double x : v) square += x*x;
      for (std::size_t c = 0; c < q; ++c) {
        v.assign(q, 0.);
        v[c] = 1.;
        for (std::size_t d = c; d < q; ++d) {
          for (std::size_t k = c; k < d; ++k) v[d] -= w.lower[d + q*k]*v[k];
          v[d] /= w.lower[d + q*d];
          square += v[d]*v[d];
        }
      }
      double slope = (base.shape - .5*q)/square + base.tail/(base.tail_at + square);
      if (base.used_power != 0.) slope += base.used_power/(base.used + square);
      if (base.half_power != 0.) slope += base.half_power/(base.half + square);
      if (base.rest_power != 0.) slope += base.rest_power/(base.rest + square);
      ridge = std::max(least, -2.*slope);
    }
    w.ridge.assign(1, ridge);
  }

  // See Directions::prepare() for the precision factor and ridge.
  bool factorize(double ridge, double tolerance, Workspace& w) const {
    w.lower = w.Pt;
    for (std::size_t c = 0; c < q; ++c) {
      w.lower[c + q*c] += ridge;
      for (std::size_t d = 0; d <= c; ++d) {
        double sum = w.lower[c + q*d];
        for (std::size_t k = 0; k < d; ++k) sum -= w.lower[c + q*k]*w.lower[d + q*k];
        if (c > d) w.lower[c + q*d] = sum/w.lower[d + q*d];
        else if (sum > tolerance) w.lower[c + q*c] = std::sqrt(sum);
        else return false;
      }
    }
    return true;
  }

  // See Directions::prepare() for the transpose solve.
  void back(const Workspace& w, std::vector<double>& v) const {
    for (std::size_t c = q; c-- > 0;) {
      for (std::size_t d = c + 1; d < q; ++d) v[c] -= w.lower[d + q*c]*v[d];
      v[c] /= w.lower[c + q*c];
    }
  }

  // See Directions::prepare() for the Gaussian and uniform mixture.
  template<class RNG>
  void draw(const Workspace& w, std::vector<double>& u, RNG& rng) const {
    const bool uniform = rng.uniform() < kUniform;
    double norm = 0.;
    u.resize(q);
    do {
      for (std::size_t c = 0; c < q; ++c) u[c] = (uniform ? 0. : w.mean[c]) + rng.normal();
      if (!uniform) back(w, u);
      norm = 0.;
      for (double x : u) norm += x*x;
    } while (!(norm > 0. && std::isfinite(norm)));
    norm = std::sqrt(norm);
    for (double& x : u) x /= norm;
  }

  // log density relative to the uniform distribution
  // See Directions::prepare() for the projected density.
  double operator()(const Radial& r, const Workspace& w) const {
    const double curvature = r.curvature + w.ridge[0];
    const double log_area = std::log(2.) + .5*q*std::log(3.14159265358979323846) - std::lgamma(.5*q);
    const double normal = log_area - log_total - .5*q*std::log(curvature) +
                          log_half_moment(static_cast<int>(q) - 1, r.linear/std::sqrt(curvature));
    const double high = std::max(normal, 0.), low = std::min(normal, 0.);
    const double at_high = normal > 0. ? 1. - kUniform : kUniform;
    return high + std::log(at_high + (1. - at_high)*std::exp(low - high));
  }
};

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Fixed gate, direction and length under a Gaussian likelihood
//'
//' Updates one exact term of `bt_r2_coefficients()` given the other parts.
//'
//' @section Model and estimand of a fixed gate:
//' Write \eqn{e=\beta/\sigma} and \eqn{L(e)\propto\exp(g^\top e-e^\top P e/2)}.
//' For term columns \eqn{J} let `map` be \eqn{M}. When open,
//' \eqn{e_J=M\delta}, \eqn{\delta=e^y u} for uniform direction \eqn{u}
//' and \eqn{y=\log\sqrt f}. When closed, \eqn{e_J=0} and the latent
//' length remains. An exchangeable factor has one shared length.
//' Preserve their joint conditional posterior, including
//' the conditional prior odds \eqn{O=\exp(\mathrm{log\_odds})} of opening.
//'
//' @section Derivation:
//' 1. Expanding \eqn{\log L} gives `pull` \eqn{=M^\top(g_J-P_{J,-J}e_{-J})}
//'    and `Pt` \eqn{=M^\top P_{JJ}M}. In `budget::conditional()` add the
//'    linear and quadratic terms along \eqn{u} only when open. Call the log
//'    kernels \eqn{G_1(y,u),G_0(y)} with the same constants omitted.
//'    Here \eqn{\ell=u^\top\mathrm{pull}} and \eqn{C=u^\top\mathrm{Pt}\,u}.
//' 2. Integrating out length and direction gives the collapsed odds, with
//'    \eqn{\mu} uniform probability on the sphere,
//'    \deqn{O\,\frac{\int e^{G_1(y,u)}\,dy\,d\mu(u)}{\int e^{G_0(y)}\,dy}.}
//' 3. Avoid integration by labeling the open state uniformly among
//'    \eqn{K} slots. For one coordinate use the two signs as separate
//'    slots of prior mass one half. Otherwise use `kCandidates` slots with
//'    proposal density \eqn{D} from `Directions::prepare()` relative to
//'    \eqn{\mu}. Keep the current slot and draw all others independently,
//'    using normalized length proposals \eqn{q_i} from `Envelope::build()`.
//' 4. The augmented density is the selected target times all unused proposals.
//'    Dividing by the product of all proposals gives selection weights
//'    \deqn{w_{\rm shut}=e^{G_0}/q_{\rm shut},\qquad w_k=O e^{G_1}/(K D(u_k)q_k).}
//'    Use \eqn{D=1} for signs. Exchangeability permits keeping slot zero
//'    for a current vector. For a compulsory term omit the closed slot and odds.
//' 5. Drawing unused slots then resampling the label is a two-block Gibbs
//'    update. Marginalizing the unused draws gives a reversible step. Refresh length after selection, or
//'    before it for the reverse transition (`backward`).
//'
//' @section What must not change:
//' Use the exact target at the retained candidate too. Keep `log_mass`
//' in the weights since proposal normalizers differ across slots.
//'
//' @section Decisions:
//' `2026-12-31-factor-share-of-r2-priors`
//'
//' @section Checks:
//' * `tests/testthat/test-gaussian-sampler.R`
//' * `tests/testthat/test-maths-budget-gates.R`
//' @noRd
template<class RNG>
void update_fixed(const Prior& prior, State& s, std::size_t j, double log_odds, Quadratic& lik, RNG& rng,
                  Workspace& w, Counts& counts, bool backward = false) {
  const Unit& unit = prior.units[j];
  const std::size_t m = unit.columns.size(), q = unit.map.size()/m, p = lik.p;
  std::vector<double>& delta = s.delta[j];
  // Likelihood of delta given the other coefficients.
  w.block.assign(m, 0.);
  for (std::size_t i = 0; i < m; ++i) {
    const std::size_t row = unit.columns[i];
    double sum = lik.g[row];
    for (std::size_t k = 0; k < p; ++k) sum -= lik.P[row + p*k]*lik.e[k];
    for (std::size_t k = 0; k < m; ++k) sum += lik.P[row + p*unit.columns[k]]*lik.e[unit.columns[k]];
    w.block[i] = sum;
  }
  w.pull.assign(q, 0.);
  w.Pt.assign(q*q, 0.);
  for (std::size_t c = 0; c < q; ++c) {
    for (std::size_t i = 0; i < m; ++i) w.pull[c] += unit.map[i + m*c]*w.block[i];
    for (std::size_t d = 0; d <= c; ++d) {
      double sum = 0.;
      for (std::size_t i = 0; i < m; ++i) for (std::size_t k = 0; k < m; ++k) {
        sum += unit.map[i + m*c]*lik.P[unit.columns[i] + p*unit.columns[k]]*unit.map[k + m*d];
      }
      w.Pt[c + q*d] = w.Pt[d + q*c] = sum;
    }
  }
  const Radial base = conditional(prior, s, j, true, true);
  const Radial shut = prior.redistribute ? conditional(prior, s, j, true, false) : base;
  const auto along = [&](const std::vector<double>& u) {
    Radial r = base;
    double size = 0.;
    for (std::size_t c = 0; c < q; ++c) {
      r.linear += u[c]*w.pull[c];
      for (std::size_t d = 0; d < q; ++d) {
        const double part = u[c]*w.Pt[c + q*d]*u[d];
        r.curvature += part;
        size += std::abs(part);
      }
    }
    // Next to a direction that the data leave open, the sum cancels to its
    // rounding error. The likelihood is flat along an open direction itself.
    r.curvature = std::max(r.curvature, 1e-15*size);
    if (!(r.curvature > 0. || (r.curvature == 0. && r.linear == 0.))) throw std::domain_error("Unresolved precision of a budget term.");
    return r;
  };
  const auto usable = [](double y) {
    const double f = std::exp(2.*y);
    return f > 0. && std::isfinite(f);
  };
  double now = .5*std::log(s.f[j]);
  const bool gated = log_odds < kInf, opened = s.open[j];
  const std::size_t last = q == 1 ? 2 : kCandidates;   // index of the closed candidate
  if (gated || !opened) w.closed.build(shut);
  if (backward && !opened) {
    const double y = refresh(shut, w.closed, now, rng, counts);
    if (usable(y)) now = y;
  }
  if (gated) {
    w.y[last] = opened ? w.closed.draw(rng) : now;
    w.weight[last] = usable(w.y[last]) ? shut(w.y[last]) - w.closed(w.y[last]) + w.closed.log_mass : -kInf;
  } else {
    w.weight[last] = -kInf;
  }
  Directions directions{q};
  std::size_t current = last;
  if (q > 1) directions.prepare(base, w);
  for (std::size_t k = 0; k < last; ++k) {
    std::vector<double>& u = w.direction[k];
    bool keep = false;
    if (q == 1) {
      u.assign(1, k == 0 ? 1. : -1.);
      keep = opened && (delta[0] > 0.) == (k == 0);
    } else if (opened && k == 0) {
      keep = true;
      const double length = std::sqrt(std::inner_product(delta.begin(), delta.end(), delta.begin(), 0.));
      u = delta;
      for (double& x : u) x /= length;
    } else {
      directions.draw(w, u, rng);
    }
    if (keep) current = k;
    w.radial[k] = along(u);
    w.open[k].build(w.radial[k]);
    if (backward && keep) {
      const double next = refresh(w.radial[k], w.open[k], now, rng, counts);
      if (usable(next)) now = next;
    }
    const double y = w.y[k] = keep ? now : w.open[k].draw(rng);
    w.weight[k] = !usable(y) ? -kInf : (gated ? log_odds : 0.) - std::log(static_cast<double>(last)) +
      w.radial[k](y) - w.open[k](y) + w.open[k].log_mass - (q == 1 ? 0. : directions(w.radial[k], w));
  }
  const double high = *std::max_element(w.weight, w.weight + last + 1);
  if (!std::isfinite(high)) throw std::domain_error("Undefined variance density.");
  double total = 0.;
  for (std::size_t k = 0; k <= last; ++k) total += std::exp(w.weight[k] - high);
  double remaining = rng.uniform()*total;
  std::size_t choice = current;
  for (std::size_t k = 0; k <= last; ++k) {
    const double mass = std::exp(w.weight[k] - high);
    if (remaining < mass) { choice = k; break; }
    remaining -= mass;
  }
  const bool open = choice < last;
  double y = w.y[choice];
  if (!backward) {
    const double proposal = open ? refresh(w.radial[choice], w.open[choice], y, rng, counts) :
                                   refresh(shut, w.closed, y, rng, counts);
    if (usable(proposal)) y = proposal;
  }
  const double length = std::exp(y);
  s.f[j] = length*length;
  s.open[j] = open;
  delta.assign(q, 0.);
  if (open) for (std::size_t c = 0; c < q; ++c) delta[c] = length*w.direction[choice][c];
  for (std::size_t i = 0; i < m; ++i) {
    double value = 0.;
    for (std::size_t c = 0; c < q; ++c) value += unit.map[i + m*c]*delta[c];
    lik.e[unit.columns[i]] = value;
  }
}

// See budget::conditional() and Envelope::build() for a single closed part.
template<class RNG>
void refresh_half(const Prior& prior, State& s, std::size_t j, bool fixed, RNG& rng, Workspace& w) {
  double& part = fixed ? s.f[j] : s.h[j];
  const Radial r = conditional(prior, s, j, fixed, false);
  w.closed.build(r);
  const double before = .5*std::log(part), y = w.closed.draw(rng);
  const double value = std::exp(2.*y);
  if (!(value > 0.) || !std::isfinite(value)) return;
  if (std::log(rng.uniform()) < r(y) - w.closed(y) - r(before) + w.closed(before)) part = value;
}

// See orbit_detail::log_gamma() for the rejection bound and Gamma split. Here every shape uses the boost.
template<class RNG>
double log_gamma_draw(double shape, RNG& rng) {
  // Marsaglia and Tsang with the shape + 1 boost on the log scale
  const double d = shape + 1. - 1./3., c = 1./std::sqrt(9.*d);
  double value;
  for (;;) {
    const double x = rng.normal(), t = 1. + c*x;
    if (!(t > 0.)) continue;
    const double v = t*t*t, u = rng.uniform();
    if (std::log(u) < .5*x*x + d - d*v + d*std::log(v)) { value = std::log(d*v); break; }
  }
  return value - rng.exponential()/shape;
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Joint update of units with no open part
//'
//' Refreshes their total, proportions and splits.
//'
//' @section Model and estimand of the closed units:
//' Condition on the gates and all open units. Entirely closed units
//' \eqn{C} have no likelihood term. Preserve their conditional prior from
//' `log_parts()`. Let \eqn{x=\sum_{j\in C}v_j}, \eqn{B=\sum_{j\in C}\alpha_j}
//' and `rest` \eqn{=S} be the sum of the remaining amounts.
//'
//' @section Derivation:
//' 1. Setting \eqn{v_j=x p_j} for the closed units has Jacobian
//'    \eqn{x^{|C|-1}}. Thus the product of their amount powers yields
//'    \eqn{x^{B-1}\prod_{j\in C}p_j^{\alpha_j-1}} including the Jacobian.
//'    The splits remain independent Betas.
//' 2. For removal, or if all units are closed, the density in \eqn{x} is
//'    \deqn{p(x\mid S)\propto x^{B-1}(S+x)^{a-A}(1+S+x)^{-a-b}.}
//'    With redistribution and \eqn{S>0}, the signal total stays at \eqn{S},
//'    leaving \eqn{x^{B-1}(S+x)^{-A}}. The change to half log total
//'    multiplies by \eqn{2x}. Use the independence step of `Envelope::build()`.
//' 3. Even on rejection, normalize independent unit-rate Gamma draws of
//'    shapes \eqn{\alpha_j} to redraw the Dirichlet proportions, and pairs
//'    of shapes \eqn{c_j,d_j} for splits, by the partition in `bt_program()`.
//'
//' @section What must not change:
//' A closed half with an open partner is outside this group. Its conditional
//' law is given by `budget::conditional()`.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-gaussian-sampler.R`
//' * `tests/testthat/test-maths-budget-gates.R`
//' @noRd
template<class RNG>
void refresh_closed(const Prior& prior, State& s, RNG& rng, Workspace& w) {
  Radial r;
  r.shape = 0.;
  r.rest_power = prior.a - prior.total_shape;
  r.tail = -(prior.a + prior.b);
  double total = 0.;
  std::vector<std::size_t> closed;
  for (std::size_t j = 0; j < prior.units.size(); ++j) {
    const double v = amount(prior, s, j);
    if (in_use(s, j)) { r.rest += v; continue; }
    closed.push_back(j);
    r.shape += prior.units[j].alpha;
    total += v;
  }
  if (closed.empty()) return;
  r.tail_at = 1. + r.rest;
  if (prior.redistribute && r.rest > 0.) {
    r.rest_power = -prior.total_shape;
    r.tail = 0.;
  }
  w.closed.build(r);
  const double before = .5*std::log(total), y = w.closed.draw(rng);
  if (std::log(rng.uniform()) < r(y) - w.closed(y) - r(before) + w.closed(before)) total = std::exp(2.*y);
  std::vector<double> share(closed.size());
  double top = -kInf, sum = 0.;
  for (std::size_t i = 0; i < closed.size(); ++i) top = std::max(top, share[i] = log_gamma_draw(prior.units[closed[i]].alpha, rng));
  for (double& v : share) sum += v = std::exp(v - top);
  std::vector<double> f(closed.size()), h(closed.size());
  for (std::size_t i = 0; i < closed.size(); ++i) {
    const Unit& unit = prior.units[closed[i]];
    const double v = total*share[i]/sum;
    if (unit.split()) {
      const double x = log_gamma_draw(unit.c, rng), z = log_gamma_draw(unit.d, rng);
      f[i] = v/(1. + std::exp(z - x));
      h[i] = v/(1. + std::exp(x - z));
      if (!(f[i] > 0. && h[i] > 0.)) return;
    } else {
      (unit.fixed ? f : h)[i] = v;
      if (!(v > 0.)) return;
    }
    if (!std::isfinite(v)) return;
  }
  for (std::size_t i = 0; i < closed.size(); ++i) {
    s.f[closed[i]] = f[i];
    s.h[closed[i]] = h[i];
  }
}

// See log_parts() for the factor in the full signal variance.
inline double log_total(const Prior& prior, const State& s) {
  double total = prior.redistribute ? open_total(prior, s) : 0.;
  if (!(total > 0.)) for (std::size_t j = 0; j < prior.units.size(); ++j) total += amount(prior, s, j);
  return prior.a*std::log(total) - (prior.a + prior.b)*std::log1p(total);
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Joint prior of the log variances in a budget
//'
//' Expresses the allocation of `bt_r2_budget()` in sampler coordinates.
//'
//' @section Model and estimand of the joint variance density:
//' Given the gates, take independent \eqn{r\sim\mathrm{Beta}(a,b)},
//' \eqn{\phi\sim\mathrm{Dirichlet}(\alpha)} and, at split units,
//' \eqn{\lambda_j\sim\mathrm{Beta}(c_j,d_j)}. Return the log density of
//' all existing log parts (`f` fixed, `h` random), up to a common constant.
//' An exchangeable factor has one unit across contrasts.
//' Write \eqn{A=\sum_j\alpha_j} (`total_shape`), \eqn{W=r/(1-r)}.
//'
//' @section Derivation:
//' 1. Under removal every unit keeps \eqn{v_j=W\phi_j}, even if closed.
//'    Under redistribution divide all these amounts by the sum of open
//'    unit shares, using one if none open. A unit is open if either half
//'    is open. Write \eqn{V=\sum_jv_j} and \eqn{U=W}, the sum over open
//'    units under redistribution if any open, otherwise \eqn{V}.
//' 2. Inverting, \eqn{\phi_j=v_j/V}. The Jacobian from \eqn{v} to
//'    \eqn{(V,\phi_{1:K-1})} is \eqn{V^{1-K}} for \eqn{K} units.
//'    At fixed shares \eqn{dU/dV=U/V} and \eqn{dr/dU=(1+U)^{-2}}.
//'    Hence the density in amounts, with multivariate beta \eqn{\mathrm B}, is
//'    \deqn{\frac{U^a(1+U)^{-a-b}}{\mathrm B(a,b)}\frac{\prod_j v_j^{\alpha_j-1}}{V^A\mathrm B(\alpha)}.}
//' 3. For a split write \eqn{m=f+h}, \eqn{\lambda=f/m}. Here `amount()`
//'    \eqn{v=m} except under redistribution with one open half, when
//'    \eqn{v} equals that half. With both halves counted this is the usual split
//'    \eqn{(f,h)=v(\lambda,1-\lambda)}. In all three cases
//'    \eqn{|\partial(v,\lambda)/\partial(f,h)|=v/m^2}.
//'    Multiply by the Beta density and this determinant, then by \eqn{fh}
//'    for logging both parts (by \eqn{v} for an unsplit unit). This gives
//'    \deqn{p_{\rm parts}=\frac{U^a(1+U)^{-a-b}\prod_j v_j^{\alpha_j}}{\mathrm B(a,b)V^A\mathrm B(\alpha)}\prod_{j\ {\rm split}}\frac{f_j^{c_j}h_j^{d_j}}{\mathrm B(c_j,d_j)(f_j+h_j)^{c_j+d_j}}.}
//' 4. `log_total()` gives the log factors in \eqn{U}. Only the beta
//'    normalizers are omitted. They are common across gates.
//'
//' @section What must not change:
//' Keep closed amounts in \eqn{V} and their shapes in \eqn{A}. An empty
//' open set has zero effective variance but still has a latent total.
//'
//' @section Decisions:
//' `2026-12-31-factor-share-of-r2-priors`
//'
//' @section Checks:
//' * `tests/testthat/test-gaussian-sampler.R`
//' * `tests/testthat/test-maths-budget-gates.R`
//' * `maths/checks/budget-parts.wl`
//' @noRd
inline double log_parts(const Prior& prior, const State& s) {
  double answer = 0., total = 0.;
  for (std::size_t j = 0; j < prior.units.size(); ++j) {
    const Unit& unit = prior.units[j];
    const double v = amount(prior, s, j);
    total += v;
    answer += unit.alpha*std::log(v);
    if (unit.split()) answer += unit.c*std::log(s.f[j]) + unit.d*std::log(s.h[j]) - (unit.c + unit.d)*std::log(s.f[j] + s.h[j]);
  }
  return answer - prior.total_shape*std::log(total) + log_total(prior, s);
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Slice update on a line
//'
//' Uses a finite stepping-out interval and shrinkage (Neal, 2003).
//'
//' @section Model and estimand of a scalar slice:
//' Given the remaining coordinates, preserve the density proportional to
//' \eqn{e^{D(x)}} in the chosen coordinate, where `density` returns \eqn{D}
//' including any change of variables.
//'
//' @section Derivation:
//' 1. `level` is \eqn{D(x)-E} for a unit exponential \eqn{E}. Thus the
//'    height is uniform between zero and \eqn{e^{D(x)}}. The joint density
//'    below the curve is constant, so a reversible move on the slice suffices.
//' 2. Put `x` uniformly in a cell of length `width`. Divide 199 further
//'    cells uniformly between left and right. Expand to the first outside
//'    endpoints or these limits. From another point in the resulting interval
//'    on the slice, the same grid and limits have the same probability.
//'    All crossed internal grid points lie on the slice.
//' 3. Draw uniformly inside the bracket. A rejected point shrinks its side
//'    without separating the start and eventual accepted point. Replaying
//'    the same rejections from that point thus gives the same density.
//'    Exhaustion adds only a probability of staying put.
//'
//' @section What must not change:
//' Use the random offset and random division of steps. Keep the width fixed
//' for the forward and reverse moves.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-gaussian-sampler.R`
//' * `tests/testthat/test-r2-sampler.R`
//' @noRd
template<class Density, class RNG>
double slice(Density&& density, double x, double width, RNG& rng) {
  const double start = density(x);
  if (!std::isfinite(start)) throw std::domain_error("Undefined density of a scale.");
  const double level = start - rng.exponential();
  double lo = x - width*rng.uniform(), hi = lo + width;
  const int left = static_cast<int>(200.*rng.uniform()), right = 199 - left;
  for (int i = 0; i < left && density(lo) > level; ++i) lo -= width;
  for (int i = 0; i < right && density(hi) > level; ++i) hi += width;
  for (int i = 0; i < 1000; ++i) {
    const double proposal = lo + (hi - lo)*rng.uniform();
    if (density(proposal) >= level) return proposal;
    (proposal < x ? lo : hi) = proposal;
    if (!(hi > lo)) break;
  }
  return x;
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Independent Student proposal for one coordinate
//'
//' Updates a coefficient or scale given all other coordinates.
//'
//' @section Model and estimand of the scalar independence step:
//' For the caller's log density \eqn{D(x)} in the sampled coordinate,
//' leave \eqn{e^{D(x)}/\int e^{D(u)}\,du} invariant.
//'
//' @section Derivation:
//' 1. From `start` use symmetric differences to estimate slope and negative
//'    curvature \eqn{c}. Capped steps of slope divided by \eqn{c} give
//'    `mode` \eqn{m}. If the mode or either five-width probe is outside
//'    support, use `budget::slice()` with the initial width.
//' 2. Otherwise set \eqn{s=1.05/\sqrt c}. Dividing a standard normal by the
//'    root mean square of five others gives a Student draw. Shift and scale
//'    to propose \eqn{y} with density
//'    \deqn{q(y)=\{s\sqrt5\,\mathrm B(1/2,5/2)\}^{-1}[1+(y-m)^2/(5s^2)]^{-3}.}
//' 3. `log_t` drops the common constant. Accept with probability
//'    \eqn{\min(1,e^{D(y)-D(x)}q(x)/q(y))}, balancing both directions.
//'
//' @section What must not change:
//' The starting values and choice of kernel must be independent of `x`
//' given the other coordinates. Bounds still apply to the proposed draw.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-gaussian-sampler.R`
//' @noRd
template<class Density, class RNG>
double independent(Density&& density, double x, double start, double curvature, RNG& rng) {
  double mode = start;
  const double width = 4./std::sqrt(curvature);
  for (int i = 0; i < 4; ++i) {
    const double h = .2/std::sqrt(curvature);
    const double here = density(mode), up = density(mode + h), down = density(mode - h);
    const double slope = (up - down)/(2.*h), bend = (up - 2.*here + down)/(h*h);
    if (!(std::isfinite(slope) && bend < 0. && std::isfinite(bend))) break;
    curvature = -bend;
    const double limit = 3./std::sqrt(curvature), step = std::min(limit, std::max(-limit, slope/curvature));
    mode += step;
    if (std::abs(step) < .01*limit) break;
  }
  const double reach = 5./std::sqrt(curvature);
  if (!(density(mode) > -kInf && density(mode - reach) > -kInf && density(mode + reach) > -kInf)) return slice(density, x, width, rng);
  // Student t proposal with five degrees of freedom
  double square = 0.;
  for (int i = 0; i < 5; ++i) {
    const double z = rng.normal();
    square += z*z;
  }
  const double scale = 1.05/std::sqrt(curvature), proposal = mode + scale*rng.normal()/std::sqrt(square/5.);
  const auto log_t = [&](double at) {
    const double z = (at - mode)/scale;
    return -3.*std::log1p(z*z/5.);
  };
  const double change = density(proposal) - density(x) - log_t(proposal) + log_t(x);
  return std::log(rng.uniform()) < change ? proposal : x;
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Joint change of scale of coefficients and variances
//'
//' Moves several terms along one line in log variances.
//'
//' @section Model and estimand of the common scale:
//' Condition on gates, directions, standardized innovations and ratios of
//' the moving variances. Keep the posterior of `log_parts()` times the
//' Gaussian likelihood of `update_fixed()` along this line. Hold each open
//' random variance without explicit `random_columns` fixed since it enters
//' the integrated likelihood.
//'
//' @section Derivation:
//' 1. At displacement `at` \eqn{=t}, multiply each moving variance by
//'    `ratio` \eqn{=e^{2t}}. One reference log variance and the differences
//'    from it have unit Jacobian. Its derivative in \eqn{t} is two, constant.
//'    The factors for logging all parts are already in `log_parts()`.
//' 2. Each affected coefficient scales by \eqn{e^t}. For normal coefficients
//'    the scale Jacobian per coordinate cancels the inverse SD in the density.
//'    For an exact direction only its radius changes.
//' 3. Split `e` into `own` entries \eqn{x} and the rest \eqn{z}. Expanding
//'    the quadratic leaves `linear` \eqn{=x^\top(g_x-P_{xz}z)} and
//'    `curvature` \eqn{=x^\top P_{xx}x}. Pass to `budget::slice()`
//'    \deqn{\log p_{\rm parts}(\mathrm{moved})+e^t\,\mathrm{linear}-e^{2t}\,\mathrm{curvature}/2.}
//'
//' @section What must not change:
//' Scale the stored directions times their lengths (`delta`) and the
//' likelihood coefficients together. Include closed parts in the prior.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-gaussian-sampler.R`
//' * `tests/testthat/test-r2-sampler.R`
//' @noRd
template<class RNG>
void rescale(const Prior& prior, State& s, Quadratic& lik, RNG& rng) {
  const std::size_t p = lik.p, k = prior.units.size();
  bool any = false;
  const auto moves = [&](std::size_t j) { return !s.random_open[j] || !prior.units[j].random_columns.empty(); };
  for (std::size_t j = 0; j < k; ++j) any = any || prior.units[j].fixed || moves(j);
  if (!any) return;
  std::vector<char> own(p, 0);
  for (std::size_t j = 0; j < k; ++j) {
    if (s.open[j]) for (std::size_t c : prior.units[j].columns) own[c] = 1;
    if (s.random_open[j]) for (std::size_t c : prior.units[j].random_columns) own[c] = 1;
  }
  double linear = 0., curvature = 0.;
  for (std::size_t i = 0; i < p; ++i) if (own[i]) {
    double pull = lik.g[i];
    for (std::size_t c = 0; c < p; ++c) {
      const double value = lik.P[i + p*c]*lik.e[c];
      if (own[c]) curvature += lik.e[i]*value; else pull -= value;
    }
    linear += lik.e[i]*pull;
  }
  State moved = s;
  const auto move = [&](double at) {
    const double ratio = std::exp(2.*at);
    for (std::size_t j = 0; j < k; ++j) {
      moved.f[j] = s.f[j]*ratio;
      if (moves(j)) moved.h[j] = s.h[j]*ratio;
    }
    return ratio;
  };
  const double at = slice([&](double value) {
    const double ratio = move(value), answer = log_parts(prior, moved) + linear*std::sqrt(ratio) - .5*curvature*ratio;
    return std::isnan(answer) ? -kInf : answer;
  }, 0., 1., rng);
  const double factor = std::sqrt(move(at));
  for (std::size_t j = 0; j < k; ++j) if (s.open[j]) for (double& d : moved.delta[j]) d *= factor;
  for (std::size_t i = 0; i < p; ++i) if (own[i]) lik.e[i] *= factor;
  s = std::move(moved);
}

} // namespace budget
} // namespace bt
#endif
