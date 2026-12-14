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
  int leading = 1;
  bool heterogeneous = false;
  bool use_vine = false;
  double variance_multiplier = 1.0;
  std::vector<int> sd_index;     // length p, 0-based into [0, q)
  std::vector<int> vine_order;   // length p, 0-based permutation of [0, p)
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

  std::vector<double> prop(static_cast<std::size_t>(q), 1.0);
  std::vector<double> mult(static_cast<std::size_t>(p), 1.0);
  std::vector<double> L(static_cast<std::size_t>(p * p), 0.0);
  std::vector<double> R(static_cast<std::size_t>(p * p), 0.0);

  std::vector<int> cpc_lookup;
  if (plan.use_vine) {
    cpc_lookup.assign(static_cast<std::size_t>(p * p), -1);
    for (std::size_t k = 0; k < plan.cpc_col.size(); ++k) {
      cpc_lookup[static_cast<std::size_t>(plan.cpc_i[k] * p + plan.cpc_j[k])] = plan.cpc_col[k];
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
    for (int i = 0; i < p; ++i) R[static_cast<std::size_t>(i * p + i)] = 1.0;

    if (plan.use_vine) {
      std::fill(L.begin(), L.end(), 0.0);
      for (int i = 0; i < plan.leading; ++i) L[static_cast<std::size_t>(i * p + i)] = 1.0;
      for (int i = plan.leading; i < p; ++i) {
        double rem = 1.0;
        for (int j = 0; j < i; ++j) {
          const int col = cpc_lookup[static_cast<std::size_t>(i * p + j)];
          const double raw = draws(r, col);
          if (!std::isfinite(raw) || raw < 0.0 || raw > 1.0) {
            throw Error(BT_ERR_DOMAIN, "Vine partial correlation primitive outside [0, 1].", r, col);
          }
          const double cpc = 2.0 * raw - 1.0;
          L[static_cast<std::size_t>(i * p + j)] = cpc * rem;
          rem *= std::sqrt(std::max(0.0, 1.0 - cpc * cpc));
        }
        L[static_cast<std::size_t>(i * p + i)] = rem;
        for (int j = 0; j < i; ++j) {
          double dot = 0.0;
          if (j < plan.leading) {
            dot = L[static_cast<std::size_t>(i * p + j)];
          } else {
            for (int k = 0; k <= j; ++k) {
              dot += L[static_cast<std::size_t>(i * p + k)] * L[static_cast<std::size_t>(j * p + k)];
            }
          }
          const int pi = plan.vine_order[static_cast<std::size_t>(i)];
          const int pj = plan.vine_order[static_cast<std::size_t>(j)];
          const int hi = std::max(pi, pj);
          const int lo = std::min(pi, pj);
          R[static_cast<std::size_t>(hi * p + lo)] = dot;
          R[static_cast<std::size_t>(lo * p + hi)] = dot;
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
          R[static_cast<std::size_t>(i * p + j)] = cij;
          R[static_cast<std::size_t>(j * p + i)] = cij;
        }
      }
    }

    for (std::size_t k = 0; k < n_pairs; ++k) {
      const int i = plan.pair_i[k];
      const int j = plan.pair_j[k];
      const double cij = R[static_cast<std::size_t>(i * p + j)];
      cor_out(r, static_cast<std::int64_t>(k)) = cij;
      weights_out(r, static_cast<std::int64_t>(k)) =
          mult[static_cast<std::size_t>(i)] * mult[static_cast<std::size_t>(j)] * cij;
    }
  }
}

}  // namespace bt

#endif  // BAYESTOOLS_COVARIANCE_FACTORS_HPP
