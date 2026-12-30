#ifndef BAYESTOOLS_BRIDGE_CORE_HPP
#define BAYESTOOLS_BRIDGE_CORE_HPP

#include "BayesTools_cpp20.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <span>
#include <vector>

namespace bt {

// Geyer's initial monotone positive sequence MCSE per chain with between-chain
// variance floor, matching BayesTools::bt_mean_mcse() identically.
// See `bt_mean_mcse()` for the model and derivation.
inline double chain_mean_mcse(std::span<const double> x, std::span<const std::int32_t> chains) {
  const std::size_t n = x.size();
  if (n < 2 || chains.size() != n) return kNaN;
  double scale = 0.0;
  for (double v : x) {
    if (!std::isfinite(v)) return kNaN;
    scale = std::max(scale, std::abs(v));
  }
  if (scale == 0.0) return 0.0;

  std::map<std::int32_t, std::vector<double>> by_chain;
  double grand_mean = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double s = x[i] / scale;
    by_chain[chains[i]].push_back(s);
    grand_mean += s;
  }
  grand_mean /= static_cast<double>(n);

  double within_num = 0.0;
  double between_num = 0.0;
  const std::size_t k_chains = by_chain.size();
  const double eps = std::numeric_limits<double>::epsilon();

  for (const auto& [cid, seq] : by_chain) {
    const std::size_t m = seq.size();
    if (m < 2) return kNaN;
    double mean_c = 0.0;
    for (double v : seq) mean_c += v;
    mean_c /= static_cast<double>(m);
    const double dm = mean_c - grand_mean;
    between_num += (static_cast<double>(m) / static_cast<double>(n)) * dm * dm;

    std::vector<double> d(m);
    double ss = 0.0;
    for (std::size_t i = 0; i < m; ++i) {
      d[i] = seq[i] - mean_c;
      ss += d[i] * d[i];
    }
    const double variance = ss / static_cast<double>(m - 1);
    double lrv = variance;
    if (variance > (eps * mean_c) * (eps * mean_c) && m >= 4) {
      const std::size_t lag_max = std::min(
          m - 1, static_cast<std::size_t>(std::ceil(8.0 * std::sqrt(static_cast<double>(m)))));
      auto corr = [&](std::size_t lag) {
        double num = 0.0;
        for (std::size_t i = 0; i + lag < m; ++i) num += d[i] * d[i + lag];
        return num / ss;
      };
      double sum_cummin = 0.0;
      double prev = kInf;
      for (std::size_t lag = 0; lag + 1 <= lag_max; lag += 2) {
        const double pair = corr(lag) + corr(lag + 1);
        if (!(pair > 0.0)) break;
        prev = std::min(prev, pair);
        sum_cummin += prev;
      }
      lrv = variance * std::max(1.0, 2.0 * sum_cummin - 1.0);
    }
    within_num += static_cast<double>(m) * lrv;
  }
  const double within = within_num / (static_cast<double>(n) * static_cast<double>(n));
  const double between = (k_chains >= 2) ? (between_num / static_cast<double>(k_chains - 1)) : 0.0;
  return scale * std::sqrt(std::max(within, between));
}

// Product-space / single-model active-coordinate safeguarded bridge root solver.
// Held-out posterior rows with post_covered[i] == 0 represent states m not in S
// (where proposal density g = 0); they contribute 0 to the posterior denominator
// and 0 to its slope, while remaining on the unbroken chain timeline for MCSE.
// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Bridge fixed point and uncertainty of log evidence
//'
//' Solves the normal or symmetrized bridge equation for `.bridge_solve()`.
//' See Gronau et al. (2017), A tutorial on bridge sampling, equations 12 and 13.
//'
//' @section Model and estimand of the marginal likelihood and its Monte Carlo error:
//' For data \eqn{y}, let \eqn{f} be the joint density of data and parameters
//' after transformation, \eqn{Z=\int f} the marginal likelihood, and
//' \eqn{p=f/Z} the posterior. Integration includes summation over states.
//' Given \eqn{n} held-out posterior rows and \eqn{m} independent rows from
//' a trained proposal \eqn{q}, estimate \eqn{\log Z} and its sampling SD
//' conditional on that proposal. The distributions must overlap.
//'
//' @section Derivation:
//' 1. For a common bridge function \eqn{h}, both expectations integrate
//'    the same product up to \eqn{Z}. With trial evidence \eqn{t=e^B} use
//'    \deqn{Z=\frac{E_q[fh]}{E_p[qh]},\qquad h_t=(nf+mtq)^{-1}.}
//'    The sample fixed point sets \eqn{t=\overline{fh_t}_q/\overline{qh_t}_p}.
//' 2. Write \eqn{c=\log(n/m)}, \eqn{\ell=\log(f/q)} and \eqn{S} for the logistic
//'    function. The proposal and posterior terms are respectively
//'    \deqn{A=nfh_t=S(\ell-B+c),\qquad D=mtqh_t=S(B-\ell-c).}
//'    Thus solve \eqn{r(B)=\log\bar A_q-\log\bar D_p-c=0}.
//'    A proposal where \eqn{f=0} contributes zero to \eqn{\bar A_q}.
//'    A posterior row where \eqn{q=0} contributes zero to \eqn{\bar D_p}.
//'    Both still count in the means.
//' 3. Set \eqn{B=\mathrm{offset}+b}, centering on the covered posterior median.
//'    Each side subtracts its peak log weight before exponentiating. Adding
//'    the peak back to the log mean recovers `log_mean`. Differentiating gives
//'    \deqn{-r'(B)=\frac{\overline{A(1-A)}_q}{\bar A_q}+\frac{\overline{D(1-D)}_p}{\bar D_p}=s.}
//'    Update `b` by \eqn{r/s} inside the bracket, otherwise bisect.
//' 4. Linearize the root, \eqn{\delta B\simeq\delta r/s}. Linearizing each
//'    log mean gives normalized scores \eqn{U=D/\bar D_p} and \eqn{V=A/\bar A_q}.
//'    For `first` \eqn{=a=\mathrm{MCSE}(\bar U)^2} from `chain_mean_mcse()`
//'    with the observed normalization held fixed, independent sampling gives
//'    \deqn{\widehat{\mathrm{SE}}(B)=\sqrt{a+\mathrm{var}(V)/m}/s,\qquad N_{\mathrm{eff}}=\min(n,\mathrm{var}(U)/a).}
//'    Use sample variances, ESS \eqn{n} when \eqn{a=0}, and zero proposal
//'    contribution for a singleton. No uncertainty in the fitted map is included.
//' 5. The pooled mean `overlap` and effective crossover count are
//'    \deqn{O=4\frac{m\overline{A(1-A)}_q+n\overline{D(1-D)}_p}{m+n},\qquad C=\min(n,m)O/2.}
//'    At equal sizes and the population root, \eqn{A=p/(p+q)}. Require
//'    \eqn{C\ge1} and \eqn{s>0} for a log estimate, and \eqn{|r|\le\mathrm{tol}}
//'    for convergence. Usability also needs finite error, positive posterior
//'    score mass in each chain and finite ESS at least \eqn{\min(10,n/4)}.
//'
//' @section What must not change:
//' Keep the sign and both occurrences of the sample size correction.
//' Keep uncovered rows in `right.score` on the original timeline. A finite
//' iterate alone does not establish convergence or adequate sampling.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `maths/checks/bridge-identities.wl`
//' * `tests/testthat/test-maths-t7.R`
//' * `tests/testthat/test-bridge-native.R`
//' * `tests/testthat/test-product-space-bridge.R`
//'
//' @param post_scores,prop_scores Log joint to proposal ratios.
//' @param post_covered Indicators of positive proposal support on posterior rows.
//' @param chain_ids Posterior chain membership.
//' @param maxiter,tol Update limit and absolute log residual tolerance.
//' @return Log evidence, absolute residual, overlap, coverage, error and status flags.
//' @noRd
inline bt_bridge_result_v1 solve_bridge_core(
    std::span<const double> post_scores,
    std::span<const std::uint8_t> post_covered,
    std::span<const double> prop_scores,
    std::span<const std::int32_t> chain_ids,
    int maxiter,
    double tol = 1e-10) {
  const std::size_t n_post = post_scores.size();
  const std::size_t n_prop = prop_scores.size();
  if (n_post == 0 || n_prop == 0 || post_covered.size() != n_post ||
      chain_ids.size() != n_post || maxiter < 1 || !(tol > 0.0)) {
    throw Error(BT_ERR_INVALID_ARGUMENT, "Invalid bridge solver inputs.");
  }

  bt_bridge_result_v1 out{};
  out.struct_size = static_cast<uint32_t>(sizeof(bt_bridge_result_v1));
  out.logml = kNaN;
  out.residual = kNaN;
  out.overlap = 0.0;
  out.overlap_count = 0.0;
  out.posterior_ess = kNaN;
  out.mcse_logml = kNaN;
  out.coverage_rate = 0.0;
  out.niter = 0;

  std::vector<double> covered_vals;
  covered_vals.reserve(n_post);
  for (std::size_t i = 0; i < n_post; ++i) {
    if (post_covered[i]) {
      if (!std::isfinite(post_scores[i])) {
        throw Error(BT_ERR_DOMAIN, "Covered posterior bridge score must be finite.", static_cast<std::int64_t>(i));
      }
      covered_vals.push_back(post_scores[i]);
    }
  }
  const std::size_t n_cov = covered_vals.size();
  out.coverage_rate = static_cast<double>(n_cov) / static_cast<double>(n_post);

  bool any_finite_prop = false;
  double prop_min = kInf;
  double prop_max = -kInf;
  for (std::size_t j = 0; j < n_prop; ++j) {
    if (std::isnan(prop_scores[j]) || prop_scores[j] == kInf) {
      throw Error(BT_ERR_DOMAIN, "Proposal bridge score cannot be NaN or +Inf.", static_cast<std::int64_t>(j));
    }
    if (std::isfinite(prop_scores[j])) {
      any_finite_prop = true;
      prop_min = std::min(prop_min, prop_scores[j]);
      prop_max = std::max(prop_max, prop_scores[j]);
    }
  }

  if (n_cov == 0 || !any_finite_prop) {
    return out;
  }

  std::vector<double> sorted_cov = covered_vals;
  std::sort(sorted_cov.begin(), sorted_cov.end());
  const double offset = (n_cov % 2 == 1)
      ? sorted_cov[n_cov / 2]
      : 0.5 * (sorted_cov[n_cov / 2 - 1] + sorted_cov[n_cov / 2]);

  const double c = std::log(static_cast<double>(n_post) / static_cast<double>(n_prop));
  const double lo_data = std::min(sorted_cov.front() - offset, prop_min - offset);
  const double hi_data = std::max(sorted_cov.back() - offset, prop_max - offset);
  const double margin = std::log(static_cast<double>(std::max(n_post, n_prop))) + 2.0 + std::abs(c);
  double lo = lo_data - margin;
  double hi = hi_data + margin;

  struct Balance {
    double log_mean = -kInf;
    double slope = 0.0;
    double transition = 0.0;
    std::vector<double> score;
  };

  auto eval_prop = [&](double b) {
    Balance res;
    res.score.assign(n_prop, 0.0);
    std::vector<double> lw(n_prop, -kInf);
    double peak = -kInf;
    for (std::size_t j = 0; j < n_prop; ++j) {
      if (std::isfinite(prop_scores[j])) {
        const double x = (prop_scores[j] - offset) - b + c;
        lw[j] = log_logistic(x);
        if (lw[j] > peak) peak = lw[j];
      }
    }
    if (!std::isfinite(peak)) throw Error(BT_ERR_NUMERICAL, "Proposal bridge sum has no positive terms.");
    double wsum = 0.0;
    double slope_num = 0.0;
    double trans_sum = 0.0;
    for (std::size_t j = 0; j < n_prop; ++j) {
      if (lw[j] > -kInf) {
        const double w = std::exp(lw[j] - peak);
        const double x = (prop_scores[j] - offset) - b + c;
        const double q = logistic(-x);
        const double p = logistic(x);
        res.score[j] = w;
        wsum += w;
        slope_num += w * q;
        trans_sum += p * q;
      }
    }
    const double mean_w = wsum / static_cast<double>(n_prop);
    for (double& s : res.score) s /= mean_w;
    res.log_mean = peak + std::log(mean_w);
    res.slope = slope_num / wsum;
    res.transition = trans_sum / static_cast<double>(n_prop);
    return res;
  };

  auto eval_post = [&](double b) {
    Balance res;
    res.score.assign(n_post, 0.0);
    std::vector<double> lw(n_post, -kInf);
    double peak = -kInf;
    for (std::size_t i = 0; i < n_post; ++i) {
      if (post_covered[i]) {
        const double x = b - (post_scores[i] - offset) - c;
        lw[i] = log_logistic(x);
        if (lw[i] > peak) peak = lw[i];
      }
    }
    if (!std::isfinite(peak)) throw Error(BT_ERR_NUMERICAL, "Posterior bridge sum has no positive terms.");
    double wsum = 0.0;
    double slope_num = 0.0;
    double trans_sum = 0.0;
    for (std::size_t i = 0; i < n_post; ++i) {
      if (post_covered[i]) {
        const double w = std::exp(lw[i] - peak);
        const double x = b - (post_scores[i] - offset) - c;
        const double q = logistic(-x);
        const double p = logistic(x);
        res.score[i] = w;
        wsum += w;
        slope_num += w * q;
        trans_sum += p * q;
      }
    }
    const double mean_w = wsum / static_cast<double>(n_post);
    for (double& s : res.score) s /= mean_w;
    res.log_mean = peak + std::log(mean_w);
    res.slope = slope_num / wsum;
    res.transition = trans_sum / static_cast<double>(n_post);
    return res;
  };

  auto residual_at = [&](double b) {
    const auto left = eval_prop(b);
    const auto right = eval_post(b);
    return left.log_mean - right.log_mean - c;
  };
  for (int expand = 0; expand < 20 && residual_at(lo) <= 0.0; ++expand) lo -= std::max(4.0, hi - lo);
  for (int expand = 0; expand < 20 && residual_at(hi) >= 0.0; ++expand) hi += std::max(4.0, hi - lo);

  double b = 0.0;
  if (!(b > lo && b < hi)) b = 0.5 * (lo + hi);
  int iter = 0;
  Balance left, right;
  double residual = kNaN;
  double slope = 0.0;
  bool root_conv = false;

  for (;;) {
    left = eval_prop(b);
    right = eval_post(b);
    residual = left.log_mean - right.log_mean - c;
    slope = left.slope + right.slope;
    root_conv = std::isfinite(residual) && std::abs(residual) <= tol;
    if (root_conv || iter >= maxiter) break;
    if (residual > 0.0) lo = b; else hi = b;
    const double next_b = (slope > 0.0) ? (b + residual / slope) : kNaN;
    if (std::isfinite(next_b) && next_b > lo && next_b < hi) {
      b = next_b;
    } else {
      b = 0.5 * lo + 0.5 * hi;
    }
    ++iter;
  }

  const double s1 = static_cast<double>(n_post) / static_cast<double>(n_post + n_prop);
  const double s2 = static_cast<double>(n_prop) / static_cast<double>(n_post + n_prop);
  const double overlap = 4.0 * (s2 * left.transition + s1 * right.transition);
  const double overlap_count = 0.5 * static_cast<double>(std::min(n_post, n_prop)) * overlap;
  const bool overlap_ok = (overlap_count >= 1.0) && (slope > 0.0);

  double post_ess = kNaN;
  double mcse = kNaN;
  if (n_post >= 2 && std::isfinite(slope) && slope > 0.0) {
    const double mcse_post = chain_mean_mcse(right.score, chain_ids);
    double mean_p = 0.0;
    for (double v : right.score) mean_p += v;
    mean_p /= static_cast<double>(n_post);
    double var_p = 0.0;
    for (double v : right.score) var_p += (v - mean_p) * (v - mean_p);
    var_p /= static_cast<double>(n_post - 1);

    double mean_q = 0.0;
    for (double v : left.score) mean_q += v;
    mean_q /= static_cast<double>(n_prop);
    double var_q = 0.0;
    for (double v : left.score) var_q += (v - mean_q) * (v - mean_q);
    if (n_prop >= 2) var_q /= static_cast<double>(n_prop - 1);

    if (std::isfinite(mcse_post)) {
      const double first = mcse_post * mcse_post;
      post_ess = (first == 0.0) ? static_cast<double>(n_post) : std::min(static_cast<double>(n_post), var_p / first);
      const double second = (n_prop >= 2) ? (var_q / static_cast<double>(n_prop)) : 0.0;
      mcse = std::sqrt(first + second) / slope;
    }
  }

  std::map<std::int32_t, double> chain_mass;
  for (std::size_t i = 0; i < n_post; ++i) chain_mass[chain_ids[i]] += right.score[i];
  bool chain_covered = true;
  if (chain_mass.size() > 1) {
    for (const auto& [cid, m] : chain_mass) {
      if (!(m > 0.0)) chain_covered = false;
    }
  }

  const double min_ess = std::min(10.0, 0.25 * static_cast<double>(n_post));
  const bool sampling_ok = overlap_ok && std::isfinite(post_ess) && (post_ess >= min_ess) &&
                           std::isfinite(mcse) && chain_covered;
  const bool usable = root_conv && overlap_ok && sampling_ok;

  out.logml = overlap_ok ? (offset + b) : kNaN;
  out.residual = std::abs(residual);
  out.overlap = overlap;
  out.overlap_count = overlap_count;
  out.posterior_ess = post_ess;
  out.mcse_logml = (root_conv && overlap_ok) ? mcse : kNaN;
  out.niter = iter;
  out.root_converged = root_conv ? 1 : 0;
  out.overlap_adequate = overlap_ok ? 1 : 0;
  out.sampling_adequate = sampling_ok ? 1 : 0;
  out.usable_evidence = usable ? 1 : 0;
  return out;
}

}  // namespace bt

#endif  // BAYESTOOLS_BRIDGE_CORE_HPP
