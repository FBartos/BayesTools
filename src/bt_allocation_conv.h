#ifndef BAYESTOOLS_ALLOCATION_CONV_H
#define BAYESTOOLS_ALLOCATION_CONV_H

#include "BayesTools_cpp20.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <memory>
#include <span>
#include <vector>

namespace bt {

inline constexpr std::array<double, 8> kGK15X = {
    0.000000000000000000000000000000000e+00,
    0.207784955007898467600689403773245e+00,
    0.405845151377397166906606412076961e+00,
    0.586087235467691130294144838258730e+00,
    0.741531185599394439863864773280788e+00,
    0.864864423359769072789712788640926e+00,
    0.949107912342758524526189684047851e+00,
    0.991455371120812639206854697526329e+00};

inline constexpr std::array<double, 8> kGK15WK = {
    0.209482141084727828012999174891714e+00,
    0.204432940075298892414161999234649e+00,
    0.190350578064785409913256402421014e+00,
    0.169004726639267902826583426598550e+00,
    0.140653259715525918745189590510238e+00,
    0.104790010322250183839876322541518e+00,
    0.063092092629978553290700663189204e+00,
    0.022935322010529224963732008058970e+00};

inline constexpr std::array<double, 4> kGK15WG = {
    0.417959183673469387755102040816327e+00,
    0.381830050505118944950369775488975e+00,
    0.279705391489276667901467771423780e+00,
    0.129484966168869693270611432679082e+00};

struct AdaptiveQuadResult {
  double value = 0.0;
  double abs_error = 0.0;
  bool converged = false;
};

// See beta_product_log_pdf() for the model and derivation.
template <class Fn>
inline AdaptiveQuadResult gk15_adaptive(Fn&& f, double a, double b,
                                        double rel_tol = 1e-10, double abs_tol = 1e-13,
                                        int max_subdivisions = 256) {
  auto panel = [&](double lo, double hi) {
    const double mid = 0.5 * (lo + hi);
    const double half = 0.5 * (hi - lo);
    const double f0 = f(mid);
    double rk = kGK15WK[0] * f0;
    double rg = kGK15WG[0] * f0;
    for (int k = 1; k < 8; ++k) {
      const double dx = half * kGK15X[k];
      const double fs = f(mid - dx) + f(mid + dx);
      rk += kGK15WK[k] * fs;
      if (k % 2 == 0) rg += kGK15WG[k / 2] * fs;
    }
    rk *= half;
    rg *= half;
    return std::pair<double, double>{rk, std::abs(rk - rg)};
  };

  struct Interval {
    double lo, hi, val, err;
  };
  std::vector<Interval> heap;
  heap.reserve(static_cast<std::size_t>(max_subdivisions));
  auto [v0, e0] = panel(a, b);
  heap.push_back({a, b, v0, e0});
  double total_val = v0;
  double total_err = e0;

  auto cmp = [](const Interval& x, const Interval& y) { return x.err < y.err; };
  int iter = 1;
  while (total_err > std::max(abs_tol, rel_tol * std::abs(total_val)) && iter < max_subdivisions) {
    std::pop_heap(heap.begin(), heap.end(), cmp);
    const Interval top = heap.back();
    heap.pop_back();
    const double mid = 0.5 * (top.lo + top.hi);
    if (!(mid > top.lo && mid < top.hi)) break;
    auto [vl, el] = panel(top.lo, mid);
    auto [vr, er] = panel(mid, top.hi);
    total_val += (vl + vr) - top.val;
    total_err += (el + er) - top.err;
    heap.push_back({top.lo, mid, vl, el});
    std::push_heap(heap.begin(), heap.end(), cmp);
    heap.push_back({mid, top.hi, vr, er});
    std::push_heap(heap.begin(), heap.end(), cmp);
    ++iter;
  }
  const bool ok = std::isfinite(total_val) &&
                  (total_err <= std::max(abs_tol, rel_tol * std::abs(total_val)));
  return {total_val, total_err, ok};
}

// See beta_product_log_pdf() for the model and derivation.
inline double log_beta_fn(double a, double b) noexcept {
  return std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b);
}

struct BetaFactor {
  double alpha;
  double beta;
};

// Collapse exact Dirichlet-neutral chains:
// Beta(a1, b1) * Beta(a2, b2) = Beta(a2, b1 + b2) whenever a1 == a2 + b2.
// See beta_product_log_pdf() for the model and derivation.
inline std::vector<BetaFactor> reduce_beta_factors(
    std::span<const double> alpha,
    std::span<const double> beta) {
  if (alpha.empty() || alpha.size() != beta.size()) {
    throw Error(BT_ERR_INVALID_ARGUMENT, "Beta product requires matching positive shape vectors.");
  }
  std::vector<BetaFactor> factors;
  factors.reserve(alpha.size());
  for (std::size_t i = 0; i < alpha.size(); ++i) {
    if (!std::isfinite(alpha[i]) || !std::isfinite(beta[i]) ||
        !(alpha[i] > 0.0) || !(beta[i] > 0.0)) {
      throw Error(BT_ERR_DOMAIN, "Beta shapes must be finite and strictly positive.", static_cast<std::int64_t>(i));
    }
    factors.push_back({alpha[i], beta[i]});
  }
  bool changed = true;
  while (changed && factors.size() > 1) {
    changed = false;
    for (std::size_t i = 0; i < factors.size() && !changed; ++i) {
      for (std::size_t j = 0; j < factors.size(); ++j) {
        if (i == j) continue;
        const double sum_j = factors[j].alpha + factors[j].beta;
        const double tol = 1e-12 * std::max(1.0, std::max(factors[i].alpha, sum_j));
        if (std::abs(factors[i].alpha - sum_j) <= tol) {
          factors[j].beta += factors[i].beta;
          factors.erase(factors.begin() + static_cast<std::ptrdiff_t>(i));
          changed = true;
          break;
        }
      }
    }
  }
  return factors;
}

// Adaptive piecewise Chebyshev interpolant of smooth C^infty log(phi_k(s)) on [0, s_max].
// Subdivides panels until the Chebyshev tail norm meets interp_tol so intermediate
// convolution accuracy is uniform and independent of unrelated batch evaluation points.
struct LogPhiSpline {
  static constexpr int kDegree = 24;
  static constexpr int kMaxDepth = 16;
  static constexpr std::size_t kMaxPanels = 512;
  struct Panel {
    double lo = 0.0;
    double hi = 1.0;
    std::array<double, kDegree + 1> coef{};
  };
  std::vector<Panel> panels;

  // See beta_product_log_pdf() for the model and derivation.
  template <class Fn>
  static std::unique_ptr<LogPhiSpline> build(double s_max, double da_scale, Fn&& eval_log,
                                             double interp_tol = 1e-10) {
    auto sp = std::make_unique<LogPhiSpline>();
    if (!(s_max > 0.0) || !std::isfinite(s_max)) {
      throw Error(BT_ERR_DOMAIN, "Invalid upper bound for Beta-product spline.");
    }

    std::vector<double> knots;
    knots.push_back(0.0);
    // Anchor initial step to the exponential transition scale 1 / max(1, da_scale)
    // while ensuring even ultra-small s_max (<= 1e-12) always builds a valid panel.
    double cur = 0.0;
    const double base_step = (da_scale > 4.0) ? (1.0 / da_scale) : 0.25;
    double step = std::min(base_step, s_max);
    if (!(step > 0.0)) step = s_max;
    while (cur < s_max * (1.0 - 1e-12)) {
      double next = std::min(s_max, cur + step);
      if (s_max - next < 0.25 * step) next = s_max;
      if (next <= cur) next = s_max;
      knots.push_back(next);
      cur = next;
      step *= 2.0;
    }
    if (knots.size() < 2) knots.push_back(s_max);

    std::array<double, kDegree + 1> cheb_x{};
    for (int j = 0; j <= kDegree; ++j) {
      cheb_x[j] = std::cos(kPi * static_cast<double>(j) / static_cast<double>(kDegree));
    }

    auto fit_panel = [&](double lo, double hi, double& tail_err, double& max_abs) -> Panel {
      Panel pan;
      pan.lo = lo;
      pan.hi = hi;
      const double mid = 0.5 * (lo + hi);
      const double half = 0.5 * (hi - lo);
      std::array<double, kDegree + 1> vals{};
      max_abs = 0.0;
      for (int j = 0; j <= kDegree; ++j) {
        const double x = std::clamp(mid + half * cheb_x[j], lo, hi);
        const double v = eval_log(x);
        if (!std::isfinite(v)) {
          throw Error(BT_ERR_NONCONVERGENCE, "Nonfinite intermediate Beta-product log density.");
        }
        vals[j] = v;
        max_abs = std::max(max_abs, std::abs(v));
      }
      for (int k = 0; k <= kDegree; ++k) {
        double sum = 0.0;
        for (int j = 0; j <= kDegree; ++j) {
          const double w = (j == 0 || j == kDegree) ? 0.5 : 1.0;
          sum += w * vals[j] * std::cos(kPi * static_cast<double>(k * j) / static_cast<double>(kDegree));
        }
        const double scale = (k == 0 || k == kDegree) ? (1.0 / kDegree) : (2.0 / kDegree);
        pan.coef[k] = scale * sum;
      }
      tail_err = std::abs(pan.coef[kDegree - 3]) + std::abs(pan.coef[kDegree - 2]) +
                 std::abs(pan.coef[kDegree - 1]) + std::abs(pan.coef[kDegree]);
      return pan;
    };

    std::function<void(double, double, int)> add_panel = [&](double lo, double hi, int depth) {
      double tail_err = 0.0;
      double max_abs = 0.0;
      Panel pan = fit_panel(lo, hi, tail_err, max_abs);
      const double tol = std::max(interp_tol, 1e-12 * std::max(1.0, max_abs));
      const double min_width = 1e-13 * std::max(1.0, hi);
      if (tail_err <= tol) {
        sp->panels.push_back(pan);
        return;
      }
      if (depth < kMaxDepth && (hi - lo) > min_width && sp->panels.size() + 2 <= kMaxPanels) {
        const double mid = 0.5 * (lo + hi);
        if (mid > lo && mid < hi) {
          add_panel(lo, mid, depth + 1);
          add_panel(mid, hi, depth + 1);
          return;
        }
      }
      const double hard_tol = std::max(1e-7, 1e-9 * std::max(1.0, max_abs));
      if (tail_err > hard_tol) {
        throw Error(BT_ERR_NONCONVERGENCE,
                    "Intermediate Beta-product spline interpolation did not converge.");
      }
      sp->panels.push_back(pan);
    };

    sp->panels.reserve(knots.size() * 2);
    for (std::size_t p = 0; p + 1 < knots.size(); ++p) {
      add_panel(knots[p], knots[p + 1], 0);
    }
    return sp;
  }

  // See beta_product_log_pdf() for the model and derivation.
  double eval_log(double s) const noexcept {
    if (panels.empty()) return 0.0;
    if (s <= panels.front().lo) s = panels.front().lo;
    if (s >= panels.back().hi) s = panels.back().hi;
    const auto it = std::upper_bound(
        panels.begin(), panels.end(), s,
        [](double val, const Panel& pan) { return val < pan.hi; });
    const Panel& pan = (it == panels.end()) ? panels.back() : *it;
    const double t = std::clamp((2.0 * s - (pan.lo + pan.hi)) / (pan.hi - pan.lo), -1.0, 1.0);
    double b1 = 0.0, b2 = 0.0;
    for (int j = kDegree; j >= 1; --j) {
      const double b0 = 2.0 * t * b1 - b2 + pan.coef[j];
      b2 = b1;
      b1 = b0;
    }
    return t * b1 - b2 + pan.coef[0];
  }
};

// Evaluate log f_U(u) for U = prod_{j=1}^d Beta(alpha_j, beta_j) at u_eval in (0, 1),
// or log f_S(s) for S = -log(U) > 0 when neg_log_input is true.
// Returns -Inf outside the valid support.
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Convolution of negative log beta shares
//'
//' Implements `bt_beta_product_log_pdf()` for both choices of units.
//'
//' @section Model and estimand of the product of independent beta variables:
//' Let \eqn{X_j} be independent with density
//' \eqn{x^{a_j-1}(1-x)^{b_j-1}/B(a_j,b_j)} on the unit interval.
//' Find the log density of \eqn{U=\prod_j X_j}, or of
//' \eqn{S=\sum_j(-\log X_j)} for `neg_log_input`.
//'
//' @section Derivation:
//' 1. `reduce_beta_factors()` uses the moments
//'
//' \deqn{E[X_j^k]=\frac{\Gamma(a_j+k)\Gamma(a_j+b_j)}{\Gamma(a_j)\Gamma(a_j+b_j+k)}.}
//'
//' If \eqn{a_i=a_j+b_j}, multiplication cancels gamma factors,
//' giving all moments of a beta with shapes \eqn{a_j,b_i+b_j}.
//' Moments determine the law on the unit interval. The code treats
//' differences within \eqn{10^{-12}\max(1,a_i,a_j+b_j)} as equality.
//' 2. Put \eqn{x=e^{-s}}. The Jacobian \eqn{e^{-s}} gives
//'    \eqn{g_j(s)=e^{-a_j s}(1-e^{-s})^{b_j-1}/B(a_j,b_j)}.
//'    This solves one factor. For equal \eqn{a_j=a} and all \eqn{b_j=1}
//'    the sum of \eqn{d} exponentials has density
//'    \eqn{a^d s^{d-1}e^{-as}/\Gamma(d)}. After reduction this shortcut
//'    uses \eqn{a=a_1} when every \eqn{|a_j-a_1|\le 10^{-12}\max(1,a_1)}
//'    and \eqn{|b_j-1|\le 10^{-13}}.
//' 3. Factor out `alpha_min` \eqn{m} and the singular power.
//'    `log_base` returns the logarithm of
//'
//' \deqn{\phi_j(s)=\frac{e^{-(a_j-m)s}}{B(a_j,b_j)}\left(\frac{1-e^{-s}}s\right)^{b_j-1}.}
//'
//' Thus \eqn{g_j(s)=e^{-ms}s^{b_j-1}\phi_j(s)}.
//' 4. Suppose the partial sum has this form with power parameter
//'    \eqn{a} (`B_prev`) and remainder \eqn{\phi_L}. Add a factor with
//'    parameter \eqn{b} and remainder \eqn{\phi_R}. Set the partial
//'    sum to \eqn{sw} in the convolution. Its differential \eqn{s\,dw}
//'    leaves power \eqn{a+b-1} and `convolve_log` takes the log of
//'    \eqn{\int_0^1 w^{a-1}(1-w)^{b-1}\phi_L(sw)\phi_R(s(1-w))\,dw}.
//'    At zero the integral is \eqn{B(a,b)\phi_L(0)\phi_R(0)}.
//' 5. For \eqn{a<1}, set \eqn{w=u^{1/a}/2} on the left half, giving
//'    \eqn{w^{a-1}dw=2^{-a}du/a}. For \eqn{b<1}, use the same map for
//'    \eqn{1-w} with \eqn{b}. Subtract `shift` near the mode, integrate
//'    exponentials with `gk15_adaptive()`, restore `shift` on the log scale
//'    and combine halves by log addition. For each scaled integral
//'    \eqn{I}, the summed error estimate must be at most
//'    \eqn{\max(\mathrm{abs\_tol},\mathrm{rel\_tol})|I|+10^{-300}}.
//' 6. `LogPhiSpline` interpolates log remainders between convolutions and
//'    for large batches. On each panel use degree 24 Chebyshev polynomials,
//'    cosine coefficients with half endpoint weights and Clenshaw evaluation.
//'    Restore the common factors with `B_total` \eqn{B_*=\sum_j b_j}.
//'
//' \deqn{\log f_S(s)=-ms+(B_*-1)\log s+\mathrm{lp},\qquad \log f_U(e^{-s})=\log f_S(s)+s.}
//'
//' @section What must not change:
//' Use the beta normalizer at every step. Only the original product density needs the final inverse Jacobian.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `maths/checks/contrast-identities.wl`
//' * `tests/testthat/test-maths-hypotheses.R`
//' * `tests/testthat/test-astra-final-fixes.R`
//'
//' @param alpha,beta Positive shape vectors.
//' @param u_eval Evaluation points.
//' @param out_log_pdf Destination span.
//' @param rel_tol,abs_tol Both act as relative factors in the final check.
//' @param neg_log_input Evaluate the density of the negative log product.
//' @return Writes one log height per point, with negative infinity off the open support.
//' @noRd
inline void beta_product_log_pdf(
    std::span<const double> alpha,
    std::span<const double> beta,
    std::span<const double> u_eval,
    std::span<double> out_log_pdf,
    double rel_tol = 1e-10,
    double abs_tol = 1e-14,
    bool neg_log_input = false) {
  if (u_eval.size() != out_log_pdf.size()) {
    throw Error(BT_ERR_DIMENSION_MISMATCH, "Evaluation and output vectors must have equal length.");
  }
  if (!std::isfinite(rel_tol) || !(rel_tol > 0.0) || !std::isfinite(abs_tol) || abs_tol < 0.0) {
    throw Error(BT_ERR_INVALID_ARGUMENT, "Invalid Beta product integration tolerances.");
  }
  for (std::size_t i = 0; i < u_eval.size(); ++i) {
    if (std::isnan(u_eval[i])) {
      throw Error(BT_ERR_DOMAIN, "Beta product evaluation points must not be NaN.", static_cast<std::int64_t>(i));
    }
  }
  const auto factors = reduce_beta_factors(alpha, beta);
  const std::size_t d = factors.size();

  if (d == 1) {
    const double a = factors[0].alpha;
    const double b = factors[0].beta;
    const double lb = log_beta_fn(a, b);
    for (std::size_t i = 0; i < u_eval.size(); ++i) {
      if (neg_log_input) {
        const double s = u_eval[i];
        if (!(s > 0.0 && std::isfinite(s))) {
          out_log_pdf[i] = -kInf;
        } else {
          const double log_om = (s > 1e-8) ? std::log(-std::expm1(-s))
                                           : (std::log(s) + std::log1p(s * (-0.5 + s * (1.0 / 6.0 - s / 24.0))));
          out_log_pdf[i] = -a * s + (b - 1.0) * log_om - lb;
        }
      } else {
        const double u = u_eval[i];
        if (!(u > 0.0 && u < 1.0)) {
          out_log_pdf[i] = -kInf;
        } else {
          out_log_pdf[i] = (a - 1.0) * std::log(u) + (b - 1.0) * std::log1p(-u) - lb;
        }
      }
    }
    return;
  }

  bool all_beta_one = true;
  bool equal_alpha = true;
  for (const auto& f : factors) {
    if (std::abs(f.beta - 1.0) > 1e-13) all_beta_one = false;
    if (std::abs(f.alpha - factors[0].alpha) > 1e-12 * std::max(1.0, factors[0].alpha)) {
      equal_alpha = false;
    }
  }
  if (all_beta_one && equal_alpha) {
    const double a = factors[0].alpha;
    const double log_pref = static_cast<double>(d) * std::log(a) - std::lgamma(static_cast<double>(d));
    for (std::size_t i = 0; i < u_eval.size(); ++i) {
      if (neg_log_input) {
        const double s = u_eval[i];
        if (!(s > 0.0 && std::isfinite(s))) {
          out_log_pdf[i] = -kInf;
        } else {
          out_log_pdf[i] = log_pref - a * s + static_cast<double>(d - 1) * std::log(s);
        }
      } else {
        const double u = u_eval[i];
        if (!(u > 0.0 && u < 1.0)) {
          out_log_pdf[i] = -kInf;
        } else {
          const double s = -std::log(u);
          out_log_pdf[i] = log_pref + (a - 1.0) * (-s) + static_cast<double>(d - 1) * std::log(s);
        }
      }
    }
    return;
  }

  double s_max = 0.0;
  for (double val : u_eval) {
    if (neg_log_input) {
      if (val > 0.0 && std::isfinite(val)) s_max = std::max(s_max, val);
    } else {
      if (val > 0.0 && val < 1.0) s_max = std::max(s_max, -std::log(val));
    }
  }
  if (s_max == 0.0) {
    std::fill(out_log_pdf.begin(), out_log_pdf.end(), -kInf);
    return;
  }

  auto ordered = factors;
  std::sort(ordered.begin(), ordered.end(), [](const BetaFactor& x, const BetaFactor& y) {
    if (x.alpha != y.alpha) return x.alpha < y.alpha;
    return x.beta > y.beta;
  });
  const double alpha_min = ordered[0].alpha;

  auto log_base = [&](std::size_t j, double x) noexcept {
    const double da = ordered[j].alpha - alpha_min;
    const double b = ordered[j].beta;
    const double lb = log_beta_fn(ordered[j].alpha, b);
    double log_ratio = 0.0;
    if (x > 1e-8) {
      log_ratio = std::log(-std::expm1(-x) / x);
    } else if (x > 0.0) {
      log_ratio = std::log1p(x * (-0.5 + x * (1.0 / 6.0 - x / 24.0)));
    }
    return -da * x + (b - 1.0) * log_ratio - lb;
  };

  auto convolve_log = [&](double s, double a, double b,
                          const std::function<double(double)>& log_left,
                          const std::function<double(double)>& log_right) {
    if (s <= 0.0) {
      return log_left(0.0) + log_right(0.0) + log_beta_fn(a, b);
    }

    // Maximize a 1D log-integrand over (lo, hi) with dense scan + golden section.
    auto find_mode = [&](const auto& log_fn, double lo, double hi) {
      constexpr int kScan = 33;
      double best_x = 0.5 * (lo + hi);
      double best_y = -kInf;
      int best_idx = 0;
      std::array<double, kScan> xs{};
      std::array<double, kScan> ys{};
      for (int k = 0; k < kScan; ++k) {
        const double frac = (static_cast<double>(k) + 0.5) / static_cast<double>(kScan);
        xs[k] = lo + (hi - lo) * frac;
        ys[k] = log_fn(xs[k]);
        if (ys[k] > best_y) {
          best_y = ys[k];
          best_x = xs[k];
          best_idx = k;
        }
      }
      double left = (best_idx > 0) ? xs[best_idx - 1] : lo;
      double right = (best_idx + 1 < kScan) ? xs[best_idx + 1] : hi;
      constexpr double kInvPhi = 0.6180339887498948482;
      double c = right - kInvPhi * (right - left);
      double d_pt = left + kInvPhi * (right - left);
      double fc = log_fn(c);
      double fd = log_fn(d_pt);
      for (int it = 0; it < 44; ++it) {
        if (fc > fd) {
          right = d_pt;
          d_pt = c;
          fd = fc;
          c = right - kInvPhi * (right - left);
          fc = log_fn(c);
        } else {
          left = c;
          c = d_pt;
          fc = fd;
          d_pt = left + kInvPhi * (right - left);
          fd = log_fn(d_pt);
        }
      }
      const double xm = 0.5 * (left + right);
      const double ym = log_fn(xm);
      if (ym > best_y) {
        best_x = xm;
        best_y = ym;
      }
      if (fc > best_y) {
        best_x = c;
        best_y = fc;
      }
      if (fd > best_y) {
        best_x = d_pt;
        best_y = fd;
      }
      return std::pair<double, double>{best_x, best_y};
    };

    // Integrate exp(log_fn(x)) on [lo, hi] using exact mode-centering and
    // effective-support splitting so sharply concentrated peaks never underflow
    // or trip premature stopping.
    auto integrate_log_interval = [&](const auto& log_fn, double lo, double hi) {
      auto [mode_x, shift] = find_mode(log_fn, lo, hi);
      if (!std::isfinite(shift)) {
        throw Error(BT_ERR_NONCONVERGENCE, "Nested Beta product integrand is not finite.");
      }
      // Locate tight bracket around mode where log_fn(x) - shift >= -42 (e^-42 ~ 6e-19).
      auto find_edge = [&](double a_in, double b_out) {
        if (log_fn(b_out) - shift >= -42.0) return b_out;
        double in_pt = a_in;
        double out_pt = b_out;
        for (int it = 0; it < 40; ++it) {
          const double mid = 0.5 * (in_pt + out_pt);
          if (log_fn(mid) - shift >= -42.0) in_pt = mid;
          else out_pt = mid;
        }
        return out_pt;
      };
      const double eff_lo = find_edge(mode_x, lo);
      const double eff_hi = find_edge(mode_x, hi);

      auto scaled = [&](double x) {
        const double lv = log_fn(x);
        if (!std::isfinite(lv)) return 0.0;
        const double diff = lv - shift;
        return (diff < -740.0) ? 0.0 : std::exp(diff);
      };

      // Split into up to 4 sub-intervals: [lo, eff_lo], [eff_lo, mode_x], [mode_x, eff_hi], [eff_hi, hi].
      std::array<double, 5> pts{};
      int n_pts = 0;
      auto push_pt = [&](double v) {
        if (n_pts == 0 || v > pts[n_pts - 1] + 1e-15 * std::max(1.0, hi - lo)) {
          pts[n_pts++] = v;
        }
      };
      push_pt(lo);
      push_pt(eff_lo);
      push_pt(mode_x);
      push_pt(eff_hi);
      push_pt(hi);

      // Integrate peak sub-intervals first (pure relative tolerance, abs_tol = 0) to establish scale.
      double total = 0.0;
      double total_err = 0.0;
      const double sub_rtol = std::max(1e-14, rel_tol * 0.2);
      std::array<bool, 4> is_peak{};
      for (int p = 0; p + 1 < n_pts; ++p) {
        const double mid = 0.5 * (pts[p] + pts[p + 1]);
        is_peak[p] = (mid >= eff_lo && mid <= eff_hi);
      }
      for (int pass = 0; pass < 2; ++pass) {
        for (int p = 0; p + 1 < n_pts; ++p) {
          if ((pass == 0) != is_peak[p]) continue;
          const double sub_atol = (pass == 0) ? 0.0 : (sub_rtol * std::max(total, 1e-300) * 0.05);
          const auto q = gk15_adaptive(scaled, pts[p], pts[p + 1], sub_rtol, sub_atol, 512);
          if (!q.converged || !std::isfinite(q.value)) {
            throw Error(BT_ERR_NONCONVERGENCE, "Nested Beta product convolution did not converge.");
          }
          total += q.value;
          total_err += q.abs_error;
        }
      }
      if (!(total > 0.0) || !std::isfinite(total) ||
          total_err > std::max(abs_tol, rel_tol) * std::abs(total) + 1e-300) {
        throw Error(BT_ERR_NONCONVERGENCE, "Nested Beta product convolution did not meet accuracy tolerance.");
      }
      return shift + std::log(total);
    };

    auto log_direct = [&](double w) {
      if (!(w > 0.0 && w < 1.0)) return -kInf;
      return (a - 1.0) * std::log(w) + (b - 1.0) * std::log1p(-w) +
             log_left(s * w) + log_right(s * (1.0 - w));
    };

    if (a >= 1.0 && b >= 1.0) {
      return integrate_log_interval(log_direct, 0.0, 1.0);
    }

    double log_q1 = -kInf;
    if (a < 1.0) {
      const double inv_a = 1.0 / a;
      const double log_c_left = -a * std::log(2.0) - std::log(a);
      auto log_left_warp = [&](double u) {
        if (!(u > 0.0 && u <= 1.0)) return -kInf;
        const double w = 0.5 * std::pow(u, inv_a);
        return log_c_left + (b - 1.0) * std::log1p(-w) +
               log_left(s * w) + log_right(s * (1.0 - w));
      };
      log_q1 = integrate_log_interval(log_left_warp, 0.0, 1.0);
    } else {
      log_q1 = integrate_log_interval(log_direct, 0.0, 0.5);
    }

    double log_q2 = -kInf;
    if (b < 1.0) {
      const double inv_b = 1.0 / b;
      const double log_c_right = -b * std::log(2.0) - std::log(b);
      auto log_right_warp = [&](double u) {
        if (!(u > 0.0 && u <= 1.0)) return -kInf;
        const double omw = 0.5 * std::pow(u, inv_b);
        const double w = 1.0 - omw;
        return log_c_right + (a - 1.0) * std::log(w) +
               log_left(s * w) + log_right(s * (1.0 - w));
      };
      log_q2 = integrate_log_interval(log_right_warp, 0.0, 1.0);
    } else {
      log_q2 = integrate_log_interval(log_direct, 0.5, 1.0);
    }
    return logaddexp(log_q1, log_q2);
  };

  double B_prev = ordered[0].beta;
  std::function<double(double)> cur_log_phi = [&](double s) { return log_base(0, s); };
  std::vector<std::unique_ptr<LogPhiSpline>> storage;
  storage.reserve(d > 2 ? d - 2 : 0);

  for (std::size_t step = 1; step + 1 < d; ++step) {
    const double b_cur = ordered[step].beta;
    const auto prev_fn = cur_log_phi;
    const double B_left = B_prev;
    auto eval_step = [&, step, b_cur, B_left, prev_fn](double s) {
      return convolve_log(s, B_left, b_cur, prev_fn,
                          [&](double x) { return log_base(step, x); });
    };
    const double da_scale = ordered[step].alpha - alpha_min;
    const double interp_tol = std::max(1e-11, std::min(1e-9, rel_tol));
    storage.push_back(LogPhiSpline::build(s_max, da_scale, eval_step, interp_tol));
    const LogPhiSpline* ptr = storage.back().get();
    cur_log_phi = [ptr](double s) { return ptr->eval_log(s); };
    B_prev += b_cur;
  }

  const std::size_t last = d - 1;
  const double b_last = ordered[last].beta;
  const double B_total = B_prev + b_last;

  auto eval_final = [&](double s) {
    return convolve_log(s, B_prev, b_last, cur_log_phi,
                        [&](double x) { return log_base(last, x); });
  };
  std::unique_ptr<LogPhiSpline> final_spline;
  if (u_eval.size() > 128) {
    const double da_last = ordered[last].alpha - alpha_min;
    const double interp_tol = std::max(1e-11, std::min(1e-10, rel_tol));
    final_spline = LogPhiSpline::build(s_max, da_last, eval_final, interp_tol);
  }

  for (std::size_t i = 0; i < u_eval.size(); ++i) {
    double s = 0.0;
    if (neg_log_input) {
      s = u_eval[i];
      if (!(s > 0.0 && std::isfinite(s))) {
        out_log_pdf[i] = -kInf;
        continue;
      }
    } else {
      const double u = u_eval[i];
      if (!(u > 0.0 && u < 1.0)) {
        out_log_pdf[i] = -kInf;
        continue;
      }
      s = -std::log(u);
    }
    const double lp = final_spline ? final_spline->eval_log(s) : eval_final(s);
    const double lead_s = neg_log_input ? (-alpha_min * s) : ((alpha_min - 1.0) * (-s));
    out_log_pdf[i] = lead_s + (B_total - 1.0) * std::log(s) + lp;
  }
}

// See beta_product_log_pdf() for the model and derivation.
inline void beta_product_pdf(
    std::span<const double> alpha,
    std::span<const double> beta,
    std::span<const double> u_eval,
    std::span<double> out_pdf,
    double rel_tol = 1e-10,
    double abs_tol = 1e-14) {
  beta_product_log_pdf(alpha, beta, u_eval, out_pdf, rel_tol, abs_tol);
  for (double& v : out_pdf) {
    v = std::isfinite(v) ? std::exp(v) : 0.0;
  }
}

}  // namespace bt

#endif  // BAYESTOOLS_ALLOCATION_CONV_H
