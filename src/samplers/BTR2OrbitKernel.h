#ifndef BTR2ORBITKERNEL_H_
#define BTR2ORBITKERNEL_H_

// The one-dimensional kernel of the orbit sampler of the full-model R-squared
// (src/samplers/BTR2Orbit.h), free of JAGS and R so that the sampler (JAGS'
// generator) and its test entry (r-r2-orbit.cc, R's generator) share it.
//
// Given the open share's invariant W_o = r S / (1 - r) of a budget core under
// gate_action = "remove", the share S = E_open / E has the conditional
//   p(S | W_o) proportional to S^(A_o + b - 1) (1 - S)^(A_c - 1) (S + W_o)^-(a + b)
// on (0, 1). In theta = logit(S) its log density is
//   l(theta) = (A_o + b) log S + A_c log(1 - S) - (a + b) log(S + W_o),
// unimodal for all positive a, b, A_o, A_c and W_o (log-concave for a <= A).
// The kernel draws S' exactly when a = A (z ~ Beta(A_c, A_o + b),
// S' = W_o (1 - z) / (W_o + z)) and otherwise takes a fixed number of slice
// steps in theta with the doubling procedure and its acceptance test
// (Neal 2003, sections 4.1-4.2), with a width that depends on
// (a, b, A_o, A_c, W_o) only: twice the inverse square root of the curvature
// -l''(theta*) at the closed-form mode. Everything is computed in logs:
// log S and log(1 - S) come from theta through log1p, never 1 - S from S.

#include <algorithm>
#include <cmath>
#include <limits>

namespace BayesTools {
namespace r2_orbit {

constexpr double negative_infinity = -std::numeric_limits<double>::infinity();
// The doublings of the slice interval (up to 2^30 widths) and the shrinkage
// steps before a slice step gives up and keeps its start.
constexpr int max_doublings = 30;
constexpr int max_shrinkage = 200;

// log(1 + exp(x)) without overflow or loss for large |x|.
inline double log1pexp(double x)
{
  return x > 0.0 ? x + std::log1p(std::exp(-x)) : std::log1p(std::exp(x));
}

inline double log_sum_exp(double x, double y)
{
  if (x == negative_infinity) return y;
  if (y == negative_infinity) return x;
  return std::max(x, y) + std::log1p(std::exp(-std::fabs(x - y)));
}

// log S and log(1 - S) of S = 1 / (1 + exp(-theta)).
inline void logit_parts(double theta, double *log_s, double *log_1ms)
{
  *log_s = -log1pexp(-theta);
  *log_1ms = -log1pexp(theta);
}

// The conditional of S given the invariant, through log W_o.
struct Conditional {
  double a, b, A_o, A_c, log_W_o;
};

// Whether the Beta parameter a equals the total shape A = A_o + A_c, where S'
// has an exact draw (a relative difference of 1e-12 is rounding of the sum).
inline bool exact_case(double a, double A)
{
  return std::fabs(a - A) <= 1e-12 * std::max(1.0, A);
}

inline double log_density(Conditional const &c, double theta)
{
  double log_s, log_1ms;
  logit_parts(theta, &log_s, &log_1ms);
  return (c.A_o + c.b) * log_s + c.A_c * log_1ms - (c.a + c.b) * log_sum_exp(log_s, c.log_W_o);
}

// The slice width: 2 / sqrt(-l''(theta*)) at the mode S*, the root in (0, 1)
// of Q(S) = (a - A) S^2 + [(A_o - a) - (A + b) W_o] S + (A_o + b) W_o, where
// -l''(theta*) = S* (1 - S*) sqrt(Delta) / (S* + W_o). The coefficients are
// divided by s = max(1, W_o) (the roots do not change), so that a large W_o
// does not overflow Delta. A width that is not finite and positive (rounding
// at extreme arguments) is replaced by 1; the width stays a function of the
// conditional's parameters only, as reversibility requires.
inline double slice_width(Conditional const &c)
{
  const double W_o = std::exp(c.log_W_o);
  const double A = c.A_o + c.A_c;
  const double s = std::max(1.0, W_o);
  const double W_over_s = W_o > 1.0 ? 1.0 : W_o;
  const double c2 = (c.a - A) / s;
  const double c1 = (c.A_o - c.a) / s - (A + c.b) * W_over_s;
  const double c0 = (c.A_o + c.b) * W_over_s;
  const double root = std::sqrt(c1 * c1 - 4.0 * c2 * c0);
  const double mode = c1 <= 0.0 ? 2.0 * c0 / (-c1 + root) : (c1 + root) / (-2.0 * c2);
  const double ratio = W_o > 1.0 ? 1.0 / (mode / W_o + 1.0) : 1.0 / (mode + W_o);
  const double curvature = mode * (1.0 - mode) * root * ratio;
  const double width = 2.0 / std::sqrt(curvature);
  return std::isfinite(width) && width > 0.0 ? width : 1.0;
}

// The acceptance test of a point x1 drawn from the doubled interval (L, R)
// started at x0 (Neal 2003, figure 6).
template <class Density>
bool doubling_accept(Density &f, double x0, double x1, double y, double w, double L, double R)
{
  bool differ = false;
  while (R - L > 1.1 * w) {
    const double M = 0.5 * (L + R);
    if ((x0 < M && x1 >= M) || (x0 >= M && x1 < M)) differ = true;
    if (x1 < M) R = M; else L = M;
    if (differ && !(y < f(L)) && !(y < f(R))) return false;
  }
  return true;
}

// One slice step from x0 (log density f0) with the doubling procedure and
// shrinkage. Returns the new point; on floating-point exhaustion of the
// interval the start (and *exhausted is set).
template <class Density, class Uniform, class Exponential>
double slice_step(Density &f, double x0, double f0, double w, Uniform &uniform, Exponential &exponential,
                  bool *exhausted)
{
  const double y = f0 - exponential();
  double L = x0 - w * uniform();
  double R = L + w;
  double fL = f(L), fR = f(R);
  for (int k = 0; k < max_doublings && (y < fL || y < fR); ++k) {
    if (uniform() < 0.5) {
      L -= R - L;
      fL = f(L);
    } else {
      R += R - L;
      fR = f(R);
    }
  }
  double lower = L, upper = R;
  for (int k = 0; k < max_shrinkage; ++k) {
    const double x1 = lower + uniform() * (upper - lower);
    if (y < f(x1) && doubling_accept(f, x0, x1, y, w, L, R)) return x1;
    if (x1 < x0) lower = x1; else upper = x1;
    if (!(lower < x0 && x0 < upper)) break;
  }
  *exhausted = true;
  return x0;
}

// log of a Gamma(shape, 1) draw from a Gamma generator `gamma(shape)` and a
// uniform generator: below shape 1 as log Gamma(shape + 1) + log(U) / shape,
// which keeps the logarithm of a draw that would underflow to zero.
template <class Gamma, class Uniform>
double log_gamma_draw(double shape, Gamma &gamma, Uniform &uniform)
{
  if (shape >= 1.0) return std::log(gamma(shape));
  return std::log(gamma(shape + 1.0)) + std::log(uniform()) / shape;
}

// The exact draw of S' when a = A: log S' and log(1 - S').
template <class Gamma, class Uniform>
void exact_draw(Conditional const &c, Gamma &gamma, Uniform &uniform, double *log_s, double *log_1ms)
{
  const double lx = log_gamma_draw(c.A_c, gamma, uniform);
  const double ly = log_gamma_draw(c.A_o + c.b, gamma, uniform);
  const double total = log_sum_exp(lx, ly);
  const double log_z = lx - total;
  const double log_1mz = ly - total;
  const double denominator = log_sum_exp(c.log_W_o, log_z);
  *log_s = c.log_W_o + log_1mz - denominator;
  *log_1ms = log_z + log1pexp(c.log_W_o) - denominator;
}

// The kernel's draw of S' from the state theta0 = logit(S): log S' and
// log(1 - S'). `evaluations` counts the log density evaluations, `exhausted`
// the slice steps that kept their start.
template <class Gamma, class Uniform, class Exponential>
void draw_share(Conditional const &c, double theta0, int steps, bool force_slice, Gamma &gamma,
                Uniform &uniform, Exponential &exponential, double *log_s, double *log_1ms,
                unsigned long *evaluations, unsigned long *exhausted)
{
  if (!force_slice && exact_case(c.a, c.A_o + c.A_c)) {
    exact_draw(c, gamma, uniform, log_s, log_1ms);
    return;
  }
  const double w = slice_width(c);
  auto f = [&c, evaluations](double theta) {
    ++*evaluations;
    return log_density(c, theta);
  };
  double theta = theta0;
  for (int k = 0; k < steps; ++k) {
    bool stalled = false;
    theta = slice_step(f, theta, f(theta), w, uniform, exponential, &stalled);
    if (stalled) ++*exhausted;
  }
  logit_parts(theta, log_s, log_1ms);
}

}
}

#endif
