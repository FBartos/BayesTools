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

// Conditional updates of an R-squared variance budget under a Gaussian
// likelihood. With r ~ Beta(a, b), W = r/(1-r) and phi ~ Dirichlet(alpha),
// A = sum(alpha), the unit variances v = W phi have the density
//   prod v_j^(alpha_j - 1) W^(a - A) (1 + W)^-(a + b),  W = sum v_j.
// A unit that is split by lambda ~ Beta(c, d) into f = v lambda (fixed) and
// h = v (1 - lambda) (random) contributes f^(c-1) h^(d-1) v^(alpha - c - d).
// Given all other parts, one part x therefore has the density
//   x^(s-1) (other half + x)^(alpha-c-d) (S + x)^(a-A) (1 + S + x)^-(a+b),
// with s = c, d or alpha, and S the sum of the other units and, for a split
// unit, of its other half.
//
// By default a closed part keeps its share of W. When closed shares are
// redistributed, every configuration of the gates has the prior that its open
// parts have without the others: the units with an open half divide W by the
// Dirichlet law of their concentrations, and a unit gives its amount to its
// only open half. With independent Gamma amounts G_i, unit j has the amount
// v_j = W G_j / T, with T the sum over the units with an open half. Closed
// units are held in the same scale, and a closed half as the multiple of the
// open one that lambda = f / (f + h) states, so that v is f or h when only
// this half is open and f + h otherwise. The halves then have the density
//   prod v_j^alpha_j f_j^(c-1) h_j^(d-1) (f_j + h_j)^-(c+d)
//     V^-A U^a (1 + U)^-(a + b),
// with V the sum of all v_j and U of those with an open half (all if there is
// none). The blocks of a random half divide h by weights of the open ones, so
// that a gate leaves the parts of all other halves unchanged.
//
// A fixed part is the squared length of
// the standardized coefficients of its term, whose direction is uniform. The
// Gaussian conditional likelihood of these coefficients leaves a
// one-dimensional density of log length for every direction.
//
// Each part is updated by an independence step from a piecewise log-linear
// approximation of that density, which is normalized and sampled exactly.
// The acceptance ratio uses the exact density, so the approximation affects
// the acceptance rate only.
namespace bt {
namespace budget {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kLogTwoPi = 1.837877066409345483560659472811;

// log density of y = log(length) up to a constant. The likelihood of a
// length R along a direction u is exp(linear R - curvature R^2 / 2).
struct Radial {
  double shape = 1., half = 0., half_power = 0., rest = 0., rest_power = 0., tail = 0.;
  double used = 0., used_power = 0., tail_at = 1.;   // open units under redistribution
  double level = 0., linear = 0., curvature = 0.;

  // value, first and second derivative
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
  double operator()(double y) const {
    double g, d1, d2;
    eval(y, g, d1, d2);
    return g;
  }
  // Slopes of the log density towards zero and infinity. The Gaussian
  // factor makes the upper tail lighter than any slope.
  double lower_slope() const {
    return 2.*(shape + (half > 0. ? 0. : half_power) + (rest > 0. ? 0. : rest_power) + (used > 0. ? 0. : used_power));
  }
  double upper_slope() const { return 2.*(shape + half_power + rest_power + used_power + tail); }
};

// Squared knot distance times curvature. The approximation is within an
// eighth of it, so a step is accepted with probability about 1 - .05.
constexpr double kResolution = .4;

// Piecewise log-linear density with exponential tails.
struct Envelope {
  std::vector<double> y, g, mass;
  double left = 1., right = -1., top = 0., log_mass = -kInf;

  static double segment(double width, double from, double to) {
    const double d = to - from;
    return width*std::exp(from)*(std::abs(d) < 1e-8 ? 1. + .5*d : std::expm1(d)/d);
  }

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

  // log of the approximate, unnormalized density
  double operator()(double at) const {
    const std::size_t k = y.size();
    if (at <= y[0]) return top + g[0] + left*(at - y[0]);
    if (at >= y[k-1]) return top + g[k-1] + right*(at - y[k-1]);
    const std::size_t i = std::upper_bound(y.begin(), y.end(), at) - y.begin();
    return top + g[i-1] + (g[i] - g[i-1])*(at - y[i-1])/(y[i] - y[i-1]);
  }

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

// log of int_0^inf x^k exp(x t - x^2/2) dx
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

inline bool in_use(const State& s, std::size_t j) { return s.open[j] || s.random_open[j]; }

// The amount of a unit: that of its only open half under redistribution
inline double amount(const Prior& prior, const State& s, std::size_t j) {
  if (prior.redistribute && prior.units[j].split() && !s.open[j] != !s.random_open[j]) return s.open[j] ? s.f[j] : s.h[j];
  return s.f[j] + s.h[j];
}

// The sum over the units with an open half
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

// The density of the fixed or the random half of a unit when it is 'open'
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

// Independence step within a one-dimensional density.
template<class RNG>
double refresh(const Radial& target, const Envelope& envelope, double y, RNG& rng, Counts& counts) {
  const double proposal = envelope.draw(rng);
  ++counts.proposed;
  if (!(std::log(rng.uniform()) < target(proposal) - envelope(proposal) - target(y) + envelope(y))) return y;
  ++counts.accepted;
  return proposal;
}

// Directions of N(mean, (Pt + ridge I)^-1), mixed with the uniform ones. The
// ridge is the curvature of the radial prior at the typical squared length,
// which bounds the directions that the data leave open. The columns of a
// factor in a design with empty cells can be dependent. Pt is then singular,
// up to rounding, and a positive ridge keeps the proposal proper. It affects
// only the proposal, whose density enters the weights.
struct Directions {
  std::size_t q;
  double log_total = 0.;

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

  // The lower Cholesky factor of Pt + ridge I. False if a pivot is at most
  // 'tolerance'.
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

  void back(const Workspace& w, std::vector<double>& v) const {
    for (std::size_t c = q; c-- > 0;) {
      for (std::size_t d = c + 1; d < q; ++d) v[c] -= w.lower[d + q*c]*v[d];
      v[c] /= w.lower[c + q*c];
    }
  }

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

// Fixed half of unit j. The gate, direction and length are drawn together:
// the current state and fresh draws of every other alternative compete by
// their importance weights, which leaves the conditional posterior invariant
// (one closed candidate, and one per sign or several directions when open).
// The length is then refreshed within the selected alternative, or before
// the selection when 'backward' asks for the time reversal of the update.
// 'log_odds' is the prior log odds of the open gate.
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

// A half without an open effect is independent of the data.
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

// The total of all units without an open effect, and its division, given
// the open units. This moves W when most of a budget is closed.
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

// The factor of the density log_parts() that depends on the open units under
// redistribution, and otherwise on the sum of all units.
inline double log_total(const Prior& prior, const State& s) {
  double total = prior.redistribute ? open_total(prior, s) : 0.;
  if (!(total > 0.)) for (std::size_t j = 0; j < prior.units.size(); ++j) total += amount(prior, s, j);
  return prior.a*std::log(total) - (prior.a + prior.b)*std::log1p(total);
}

// Joint log density of the logarithms of all parts, up to a constant.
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

// Slice step with stepping out for a density of one real coordinate. The
// steps are divided between the two sides at random before the expansion,
// which keeps the step reversible when they run out (Neal, 2003).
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

// Independence step for a density close to a normal one, and a slice step for
// one that a bound cuts near its mode. 'start' and 'curvature' must not
// depend on the current value x.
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

// All parts by a common factor, except for the variances of random effects in
// the likelihood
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
