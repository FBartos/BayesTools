#ifndef BAYESTOOLS_ALLOCATION_CONV_HPP
#define BAYESTOOLS_ALLOCATION_CONV_HPP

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

inline double log_beta_fn(double a, double b) noexcept {
  return std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b);
}

struct BetaFactor {
  double alpha;
  double beta;
};

// Collapse exact Dirichlet-neutral chains:
// Beta(a1, b1) * Beta(a2, b2) = Beta(a2, b1 + b2) whenever a1 == a2 + b2.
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

// Piecewise Chebyshev interpolant of smooth C^infty log(phi_k(s)) on [0, s_max].
struct LogPhiSpline {
  static constexpr int kDegree = 24;
  struct Panel {
    double lo = 0.0;
    double hi = 1.0;
    std::array<double, kDegree + 1> coef{};
  };
  std::vector<Panel> panels;

  template <class Fn>
  static std::unique_ptr<LogPhiSpline> build(double s_max, Fn&& eval_log) {
    auto sp = std::make_unique<LogPhiSpline>();
    std::vector<double> knots;
    knots.push_back(0.0);
    double cur = 0.0;
    double step = std::min(0.25, s_max);
    while (cur < s_max - 1e-12) {
      double next = std::min(s_max, cur + step);
      if (s_max - next < 0.25 * step) next = s_max;
      knots.push_back(next);
      cur = next;
      step = std::min(2.0, step * 1.6);
    }

    std::array<double, kDegree + 1> cheb_x{};
    for (int j = 0; j <= kDegree; ++j) {
      cheb_x[j] = std::cos(kPi * static_cast<double>(j) / static_cast<double>(kDegree));
    }

    sp->panels.reserve(knots.size() - 1);
    for (std::size_t p = 0; p + 1 < knots.size(); ++p) {
      Panel pan;
      pan.lo = knots[p];
      pan.hi = knots[p + 1];
      const double mid = 0.5 * (pan.lo + pan.hi);
      const double half = 0.5 * (pan.hi - pan.lo);
      std::array<double, kDegree + 1> vals{};
      for (int j = 0; j <= kDegree; ++j) {
        vals[j] = eval_log(mid + half * cheb_x[j]);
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
      sp->panels.push_back(pan);
    }
    return sp;
  }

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
// returning -Inf outside (0, 1).
inline void beta_product_log_pdf(
    std::span<const double> alpha,
    std::span<const double> beta,
    std::span<const double> u_eval,
    std::span<double> out_log_pdf,
    double rel_tol = 1e-10,
    double abs_tol = 1e-14) {
  if (u_eval.size() != out_log_pdf.size()) {
    throw Error(BT_ERR_DIMENSION_MISMATCH, "Evaluation and output vectors must have equal length.");
  }
  const auto factors = reduce_beta_factors(alpha, beta);
  const std::size_t d = factors.size();

  if (d == 1) {
    const double a = factors[0].alpha;
    const double b = factors[0].beta;
    const double lb = log_beta_fn(a, b);
    for (std::size_t i = 0; i < u_eval.size(); ++i) {
      const double u = u_eval[i];
      if (!(u > 0.0 && u < 1.0)) {
        out_log_pdf[i] = -kInf;
      } else {
        out_log_pdf[i] = (a - 1.0) * std::log(u) + (b - 1.0) * std::log1p(-u) - lb;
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
      const double u = u_eval[i];
      if (!(u > 0.0 && u < 1.0)) {
        out_log_pdf[i] = -kInf;
      } else {
        const double s = -std::log(u);
        out_log_pdf[i] = log_pref + (a - 1.0) * (-s) + static_cast<double>(d - 1) * std::log(s);
      }
    }
    return;
  }

  double s_max = 0.0;
  for (double u : u_eval) {
    if (u > 0.0 && u < 1.0) s_max = std::max(s_max, -std::log(u));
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

  static constexpr std::array<double, 11> kShiftGrid = {
      0.0, 0.001, 0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 0.999, 1.0};

  auto convolve_log = [&](double s, double a, double b,
                          const std::function<double(double)>& log_left,
                          const std::function<double(double)>& log_right) {
    if (s <= 0.0) {
      return log_left(0.0) + log_right(0.0) + log_beta_fn(a, b);
    }
    double shift = -kInf;
    for (double w : kShiftGrid) {
      shift = std::max(shift, log_left(s * w) + log_right(s * (1.0 - w)));
    }
    const double inv_a = 1.0 / a;
    const double inv_b = 1.0 / b;
    const double log_c_left = -a * std::log(2.0) - std::log(a);
    const double log_c_right = -b * std::log(2.0) - std::log(b);

    auto f_left = [&](double u) {
      const double w = 0.5 * std::pow(u, inv_a);
      const double lp = log_c_left + (b - 1.0) * std::log1p(-w) +
                        log_left(s * w) + log_right(s * (1.0 - w)) - shift;
      return std::exp(lp);
    };
    auto f_right = [&](double u) {
      const double omw = 0.5 * std::pow(u, inv_b);
      const double w = 1.0 - omw;
      const double lp = log_c_right + (a - 1.0) * std::log(w) +
                        log_left(s * w) + log_right(s * (1.0 - w)) - shift;
      return std::exp(lp);
    };
    const auto q1 = gk15_adaptive(f_left, 0.0, 1.0, rel_tol * 0.25, abs_tol * 0.1, 256);
    const auto q2 = gk15_adaptive(f_right, 0.0, 1.0, rel_tol * 0.25, abs_tol * 0.1, 256);
    const double total = q1.value + q2.value;
    if (!q1.converged || !q2.converged || !(total > 0.0) || !std::isfinite(total)) {
      throw Error(BT_ERR_NONCONVERGENCE, "Nested Beta product convolution did not converge.");
    }
    return shift + std::log(total);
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
    storage.push_back(LogPhiSpline::build(s_max, eval_step));
    const LogPhiSpline* ptr = storage.back().get();
    cur_log_phi = [ptr](double s) { return ptr->eval_log(s); };
    B_prev += b_cur;
  }

  const std::size_t last = d - 1;
  const double b_last = ordered[last].beta;
  const double B_total = B_prev + b_last;

  for (std::size_t i = 0; i < u_eval.size(); ++i) {
    const double u = u_eval[i];
    if (!(u > 0.0 && u < 1.0)) {
      out_log_pdf[i] = -kInf;
      continue;
    }
    const double s = -std::log(u);
    const double lp = convolve_log(s, B_prev, b_last, cur_log_phi,
                                   [&](double x) { return log_base(last, x); });
    out_log_pdf[i] = (alpha_min - 1.0) * (-s) + (B_total - 1.0) * std::log(s) + lp;
  }
}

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

#endif  // BAYESTOOLS_ALLOCATION_CONV_HPP
