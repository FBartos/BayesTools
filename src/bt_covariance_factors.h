#ifndef BAYESTOOLS_COVARIANCE_FACTORS_HPP
#define BAYESTOOLS_COVARIANCE_FACTORS_HPP

#include "BayesTools_cpp20.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>
#include <vector>

namespace bt {

enum class CovStructure : std::int32_t {
  kUS = 0,
  kDiag = 1,
  kID = 2,
  kCS = 3,
  kHCS = 4,
  kAR = 5,
  kHAR = 6,
  kCAR = 7
};

struct CovPlan {
  CovStructure structure = CovStructure::kUS;
  int p = 1;
  int q = 1;
  bool heterogeneous = false;
  bool use_vine = false;
  double variance_multiplier = 1.0;
  std::vector<int> sd_index;     // length p, 0-based into [0, q)
  std::vector<int> vine_order;   // length p, 0-based permutation of [0, p)
  std::vector<int> vine_first;   // length p, 0-based vine position of the first column of the unit
  std::vector<double> car_index; // length p (only for kCAR)
  std::vector<int> pair_i;       // 0-based row indices matching bt_covariance()$pairs
  std::vector<int> pair_j;       // 0-based col indices matching bt_covariance()$pairs
  std::vector<int> share_cols;   // length q - 1 if heterogeneous
  std::vector<int> axis_cols;    // length q if independent-axis RMS parameterization
  int cor_col = -1;              // scalar correlation col if !use_vine && has_cor
  std::vector<int> cpc_i;
  std::vector<int> cpc_j;
  std::vector<int> cpc_col;
};

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Random coefficient covariance factors for one draw
//'
//' Evaluates the native plan of `bt_covariance_at()`.
//'
//' @section Model and estimand of the covariance factors:
//' Given the primitives of `bt_covariance()`, the random coefficients
//' have covariance \eqn{DRD} per unit of common variance. Return the
//' diagonal `mult` of \eqn{D}, and for each stored pair the correlation
//' \eqn{R_{ij}} and covariance weight \eqn{D_{ii}R_{ij}D_{jj}}.
//'
//' @section Derivation:
//' 1. Use the allocation and correlation laws derived in `bt_covariance()`.
//'    `share_cols` split the remaining stick into `prop`. Map distinct
//'    SDs to columns by `sd_index`, taking the square root of each
//'    proportion times `variance_multiplier`. Common multipliers are one.
//'    Separate `axis_cols` instead use SDs divided by their RMS over
//'    distinct axes, with denominator one when all vanish.
//' 2. In vine order start `rem` at one for each row. For the columns before
//'    its unit (`vine_first`) store `rem` times the partial
//'    \eqn{c=2\,\mathrm{raw}-1}, multiply `rem` by \eqn{\sqrt{1-c^2}}
//'    and finish with `rem` on the diagonal. Rotate the stored entries by the
//'    partials of the earlier columns of the unit, as in `bt_covariance()`.
//'    The correlations within a unit are zero. For the permutation \eqn{U}
//'    taking vine rows to design order, a covariance factor is \eqn{DUL}.
//'    Row dot products scattered by `vine_order` give \eqn{R=ULL^\top U^\top}.
//' 3. Without a vine, fill the off-diagonals directly with zero for
//'    independence, \eqn{\rho} for compound symmetry or \eqn{\rho^h}
//'    for autoregression. Use column distance for AR and absolute
//'    `car_index` distance for CAR. `bt_correlation_factor()` supplies
//'    the corresponding triangular factors separately.
//' 4. Write `sd_out` in design order and `cor_out` and `weights_out`
//'    in pair order. These are deterministic values. No density changes
//'    variables here.
//'
//' @section What must not change:
//' Leave the common variance outside. A shared SD enters the RMS once.
//' The kernel already accounts for both orders of an off-diagonal pair.
//'
//' @section Decisions:
//' `2026-10-30-centered-factors-are-exchangeable-units`
//'
//' @section Checks:
//' * `tests/testthat/test-covariance.R`
//' * `tests/testthat/test-maths-allocation.R`
//' * `tests/testthat/test-maths-normal-scales.R`
//' @noRd
inline void evaluate_covariance_factors(
    const CovPlan& plan,
    const MatConst& draws,
    MatMut& weights_out,
    MatMut& sd_out,
    MatMut& cor_out) {
  const std::int64_t n = draws.nrow;
  const int p = plan.p;
  const int q = plan.q;
  const std::size_t n_pairs = plan.pair_i.size();
  if (p < 1 || q < 1 ||
      weights_out.nrow != n || weights_out.ncol != static_cast<std::int64_t>(n_pairs) ||
      sd_out.nrow != n || sd_out.ncol != p ||
      cor_out.nrow != n || cor_out.ncol != static_cast<std::int64_t>(n_pairs)) {
    throw Error(BT_ERR_DIMENSION_MISMATCH, "Mismatched covariance output dimensions.");
  }

  const std::size_t p_sz = static_cast<std::size_t>(p);
  if (p_sz > std::numeric_limits<std::size_t>::max() / p_sz) {
    throw Error(BT_ERR_DIMENSION_MISMATCH, "Covariance dimension overflows addressable buffer size.");
  }
  const std::size_t pp = p_sz * p_sz;
  std::vector<double> prop(static_cast<std::size_t>(q), 1.0);
  std::vector<double> mult(p_sz, 1.0);
  std::vector<double> L(pp, 0.0);
  std::vector<double> R(pp, 0.0);

  auto idx = [p_sz](int i, int j) noexcept -> std::size_t {
    return static_cast<std::size_t>(i) * p_sz + static_cast<std::size_t>(j);
  };

  std::vector<int> cpc_lookup;
  std::vector<double> C;
  std::vector<double> S;
  if (plan.use_vine) {
    C.assign(pp, 0.0);
    S.assign(pp, 1.0);
    cpc_lookup.assign(pp, -1);
    for (std::size_t k = 0; k < plan.cpc_col.size(); ++k) {
      cpc_lookup[idx(plan.cpc_i[k], plan.cpc_j[k])] = plan.cpc_col[k];
    }
  }

  for (std::int64_t r = 0; r < n; ++r) {
    if (!plan.axis_cols.empty()) {
      double s = 0.0;
      for (int j = 0; j < q; ++j) {
        const double a = draws(r, plan.axis_cols[static_cast<std::size_t>(j)]);
        if (!std::isfinite(a)) {
          throw Error(BT_ERR_DOMAIN, "Nonfinite axis SD draw.", r, j);
        }
        prop[static_cast<std::size_t>(j)] = a;
        s += a * a;
      }
      const double rms = std::sqrt(s / static_cast<double>(q) + (s == 0.0 ? 1.0 : 0.0));
      for (int j = 0; j < p; ++j) {
        mult[static_cast<std::size_t>(j)] =
            prop[static_cast<std::size_t>(plan.sd_index[static_cast<std::size_t>(j)])] / rms;
      }
    } else if (plan.heterogeneous) {
      double rem = 1.0;
      for (int j = 0; j < q - 1; ++j) {
        const double s = draws(r, plan.share_cols[static_cast<std::size_t>(j)]);
        if (!std::isfinite(s) || s < 0.0 || s > 1.0) {
          throw Error(BT_ERR_DOMAIN, "Covariance stick share outside [0, 1].", r, j);
        }
        prop[static_cast<std::size_t>(j)] = rem * s;
        rem *= (1.0 - s);
      }
      prop[static_cast<std::size_t>(q - 1)] = rem;
      for (int j = 0; j < p; ++j) {
        const double w = plan.variance_multiplier *
                         prop[static_cast<std::size_t>(plan.sd_index[static_cast<std::size_t>(j)])];
        mult[static_cast<std::size_t>(j)] = std::sqrt(std::max(0.0, w));
      }
    } else {
      std::fill(mult.begin(), mult.end(), 1.0);
    }

    for (int j = 0; j < p; ++j) sd_out(r, j) = mult[static_cast<std::size_t>(j)];

    std::fill(R.begin(), R.end(), 0.0);
    for (int i = 0; i < p; ++i) R[idx(i, i)] = 1.0;

    if (plan.use_vine) {
      std::fill(L.begin(), L.end(), 0.0);
      for (int i = 0; i < p; ++i) {
        const int before = plan.vine_first[static_cast<std::size_t>(i)];
        double rem = 1.0;
        for (int j = 0; j < before; ++j) {
          const int col = cpc_lookup[idx(i, j)];
          const double raw = draws(r, col);
          if (!std::isfinite(raw) || raw < 0.0 || raw > 1.0) {
            throw Error(BT_ERR_DOMAIN, "Vine partial correlation primitive outside [0, 1].", r, col);
          }
          const double cpc = 2.0 * raw - 1.0;
          L[idx(i, j)] = cpc * rem;
          C[idx(i, j)] = cpc;
          S[idx(i, j)] = std::sqrt(std::max(0.0, 1.0 - cpc * cpc));
          rem *= S[idx(i, j)];
        }
        L[idx(i, i)] = rem;
        for (int t = i - 1; t >= before; --t) {
          double carry = 0.0;
          for (int j = 0; j < before; ++j) {
            const double z = L[idx(i, j)];
            L[idx(i, j)] = z * S[idx(t, j)] - C[idx(t, j)] * carry;
            carry = carry * S[idx(t, j)] + C[idx(t, j)] * z;
          }
          L[idx(i, t)] = -carry;
        }
        for (int j = 0; j < before; ++j) {
          double dot = 0.0;
          for (int k = 0; k <= j; ++k) {
            dot += L[idx(i, k)] * L[idx(j, k)];
          }
          const int pi = plan.vine_order[static_cast<std::size_t>(i)];
          const int pj = plan.vine_order[static_cast<std::size_t>(j)];
          const int hi = std::max(pi, pj);
          const int lo = std::min(pi, pj);
          R[idx(hi, lo)] = dot;
          R[idx(lo, hi)] = dot;
        }
      }
    } else if (plan.cor_col >= 0) {
      const double rho = draws(r, plan.cor_col);
      if (!std::isfinite(rho)) {
        throw Error(BT_ERR_DOMAIN, "Nonfinite scalar correlation draw.", r, plan.cor_col);
      }
      for (int i = 1; i < p; ++i) {
        for (int j = 0; j < i; ++j) {
          double cij = rho;
          if (plan.structure == CovStructure::kCAR) {
            const double lag = std::abs(plan.car_index[static_cast<std::size_t>(i)] -
                                        plan.car_index[static_cast<std::size_t>(j)]);
            cij = std::pow(rho, lag);
          } else if (plan.structure == CovStructure::kAR || plan.structure == CovStructure::kHAR) {
            cij = std::pow(rho, static_cast<double>(i - j));
          }
          R[idx(i, j)] = cij;
          R[idx(j, i)] = cij;
        }
      }
    }

    for (std::size_t k = 0; k < n_pairs; ++k) {
      const int i = plan.pair_i[k];
      const int j = plan.pair_j[k];
      const double cij = R[idx(i, j)];
      cor_out(r, static_cast<std::int64_t>(k)) = cij;
      weights_out(r, static_cast<std::int64_t>(k)) =
          mult[static_cast<std::size_t>(i)] * mult[static_cast<std::size_t>(j)] * cij;
    }
  }
}

}  // namespace bt

#endif  // BAYESTOOLS_COVARIANCE_FACTORS_HPP
