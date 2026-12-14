#ifndef BAYESTOOLS_SUMMARIES_HPP
#define BAYESTOOLS_SUMMARIES_HPP

#include "BayesTools_cpp20.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <span>
#include <vector>

namespace bt {

inline void pairwise_prefix(std::vector<double>& w) {
  const std::size_t n = w.size();
  if (n < 2) return;
  const std::size_t half = n / 2;
  std::vector<double> pairs(half);
  for (std::size_t i = 0; i < half; ++i) {
    pairs[i] = w[2 * i] + w[2 * i + 1];
  }
  pairwise_prefix(pairs);
  for (std::size_t i = 0; i < half; ++i) {
    w[2 * i + 1] = pairs[i];
  }
  for (std::size_t i = 0; i < half; ++i) {
    const std::size_t odd = 2 * i + 2;
    if (odd < n) w[odd] = pairs[i] + w[odd];
  }
}

inline void weighted_summaries(
    const MatConst& draws,
    std::span<const double> log_weights,
    std::span<const double> probs,
    MatMut& out) {
  const std::int64_t n = draws.nrow;
  const std::int64_t p = draws.ncol;
  const std::size_t n_probs = probs.size();
  if (n < 1 || static_cast<std::int64_t>(log_weights.size()) != n ||
      out.nrow != p || out.ncol != static_cast<std::int64_t>(2 + n_probs)) {
    throw Error(BT_ERR_DIMENSION_MISMATCH, "Invalid dimensions for weighted summaries.");
  }

  double peak = -kInf;
  for (double lw : log_weights) {
    if (!std::isfinite(lw)) throw Error(BT_ERR_DOMAIN, "Nonfinite log weight.");
    if (lw > peak) peak = lw;
  }
  std::vector<double> w(static_cast<std::size_t>(n));
  for (std::int64_t i = 0; i < n; ++i) {
    w[static_cast<std::size_t>(i)] = std::exp(log_weights[static_cast<std::size_t>(i)] - peak);
  }
  std::vector<double> w_pref = w;
  pairwise_prefix(w_pref);
  const double total_w = w_pref.back();
  if (!(total_w > 0.0) || !std::isfinite(total_w)) throw Error(BT_ERR_NUMERICAL, "Invalid total weight.");
  for (double& wi : w) wi /= total_w;

  bool need_lo = false, need_hi = false;
  for (double pr : probs) {
    if (!std::isfinite(pr) || pr < 0.0 || pr > 1.0) throw Error(BT_ERR_DOMAIN, "Invalid quantile probability.");
    if (pr <= 0.5) need_lo = true;
    else if (pr < 1.0) need_hi = true;
  }

  const double eps8 = 8.0 * std::numeric_limits<double>::epsilon();
  std::vector<std::size_t> order(static_cast<std::size_t>(n));
  std::vector<double> cdf, rev_cdf;

  for (std::int64_t j = 0; j < p; ++j) {
    const double first = draws(0, j);
    bool constant = true;
    bool any_inf = false;
    double max_val = first;
    for (std::int64_t i = 0; i < n; ++i) {
      const double v = draws(i, j);
      if (std::isnan(v)) throw Error(BT_ERR_DOMAIN, "NA draw value in weighted summary.", i, j);
      if (v != first) constant = false;
      if (std::isinf(v)) any_inf = true;
      if (v > max_val) max_val = v;
    }
    if (constant) {
      out(j, 0) = first;
      out(j, 1) = std::isinf(first) ? kNaN : 0.0;
      for (std::size_t k = 0; k < n_probs; ++k) out(j, static_cast<std::int64_t>(2 + k)) = first;
      continue;
    }
    double mu = kInf;
    double sd = kNaN;
    if (!any_inf) {
      mu = 0.0;
      for (std::int64_t i = 0; i < n; ++i) mu += w[static_cast<std::size_t>(i)] * draws(i, j);
      double vsum = 0.0;
      for (std::int64_t i = 0; i < n; ++i) {
        const double d = draws(i, j) - mu;
        vsum += w[static_cast<std::size_t>(i)] * d * d;
      }
      sd = std::sqrt(std::max(0.0, vsum));
    }
    out(j, 0) = mu;
    out(j, 1) = sd;

    if (n_probs > 0) {
      std::iota(order.begin(), order.end(), 0);
      std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return draws(static_cast<std::int64_t>(a), j) < draws(static_cast<std::int64_t>(b), j);
      });
      if (need_lo) {
        cdf.resize(static_cast<std::size_t>(n));
        for (std::size_t i = 0; i < static_cast<std::size_t>(n); ++i) cdf[i] = w[order[i]];
        pairwise_prefix(cdf);
      }
      if (need_hi) {
        rev_cdf.resize(static_cast<std::size_t>(n));
        for (std::size_t i = 0; i < static_cast<std::size_t>(n); ++i) {
          rev_cdf[i] = w[order[static_cast<std::size_t>(n) - 1 - i]];
        }
        pairwise_prefix(rev_cdf);
      }
      for (std::size_t k = 0; k < n_probs; ++k) {
        const double pr = probs[k];
        if (pr == 1.0) {
          out(j, static_cast<std::int64_t>(2 + k)) = max_val;
        } else if (pr <= 0.5) {
          const double target = pr * (1.0 - eps8);
          const auto it = std::lower_bound(cdf.begin(), cdf.end(), target);
          const std::size_t idx = (it == cdf.end()) ? (static_cast<std::size_t>(n) - 1)
                                                    : static_cast<std::size_t>(it - cdf.begin());
          out(j, static_cast<std::int64_t>(2 + k)) = draws(static_cast<std::int64_t>(order[idx]), j);
        } else {
          const double target = (1.0 - pr) * (1.0 + eps8);
          const auto it = std::upper_bound(rev_cdf.begin(), rev_cdf.end(), target);
          const std::size_t idx = (it == rev_cdf.end()) ? (static_cast<std::size_t>(n) - 1)
                                                        : static_cast<std::size_t>(it - rev_cdf.begin());
          out(j, static_cast<std::int64_t>(2 + k)) =
              draws(static_cast<std::int64_t>(order[static_cast<std::size_t>(n) - 1 - idx]), j);
        }
      }
    }
  }
}

}  // namespace bt

#endif  // BAYESTOOLS_SUMMARIES_HPP
