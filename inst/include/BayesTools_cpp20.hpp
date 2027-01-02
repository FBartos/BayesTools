#ifndef BAYESTOOLS_CPP20_HPP
#define BAYESTOOLS_CPP20_HPP

#include "BayesTools_api.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

namespace bt {

inline constexpr double kPi = 3.141592653589793238462643383279502884;
inline constexpr double kLog2Pi = 1.837877066409345483560659472811235279;
inline constexpr double kInvSqrt2 = 0.707106781186547524400844362104849039;
inline constexpr double kInf = std::numeric_limits<double>::infinity();
inline constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

class Error : public std::runtime_error {
public:
  bt_status_t code;
  std::int64_t row;
  std::int64_t col;

  Error(bt_status_t c, const std::string& msg, std::int64_t r = -1, std::int64_t k = -1)
      : std::runtime_error(msg), code(c), row(r), col(k) {}
};

inline void write_error(bt_error_v1* err, bt_status_t code, const char* msg,
                        std::int64_t row = -1, std::int64_t col = -1) noexcept {
  if (!err) return;
  err->struct_size = static_cast<uint32_t>(sizeof(bt_error_v1));
  err->code = static_cast<int32_t>(code);
  err->row = row;
  err->col = col;
  if (!msg) {
    err->message[0] = '\0';
  } else {
    std::snprintf(err->message, sizeof(err->message), "%s", msg);
  }
}

template <class Fn>
inline bt_status_t guard_abi(bt_error_v1* err, Fn&& fn) noexcept {
  bt_error_init(err);
  try {
    fn();
    return BT_OK;
  } catch (const Error& e) {
    write_error(err, e.code, e.what(), e.row, e.col);
    return e.code;
  } catch (const std::invalid_argument& e) {
    write_error(err, BT_ERR_INVALID_ARGUMENT, e.what());
    return BT_ERR_INVALID_ARGUMENT;
  } catch (const std::domain_error& e) {
    write_error(err, BT_ERR_DOMAIN, e.what());
    return BT_ERR_DOMAIN;
  } catch (const std::exception& e) {
    write_error(err, BT_ERR_INTERNAL, e.what());
    return BT_ERR_INTERNAL;
  } catch (...) {
    write_error(err, BT_ERR_INTERNAL, "Unknown native error.");
    return BT_ERR_INTERNAL;
  }
}

struct MatConst {
  const double* data = nullptr;
  std::int64_t nrow = 0;
  std::int64_t ncol = 0;
  std::int64_t stride = 0;

  explicit MatConst(const bt_matrix_view_v1& v)
      : data(v.data), nrow(v.nrow), ncol(v.ncol), stride(v.col_stride) {
    if (nrow < 0 || ncol < 0 || stride < nrow || (nrow > 0 && ncol > 0 && !data)) {
      throw Error(BT_ERR_INVALID_ARGUMENT, "Invalid constant matrix view.");
    }
    if (ncol > 0 && stride > 0) {
      constexpr std::uint64_t kMaxIndex = static_cast<std::uint64_t>(std::numeric_limits<std::ptrdiff_t>::max());
      if (static_cast<std::uint64_t>(ncol) > kMaxIndex / static_cast<std::uint64_t>(stride)) {
        throw Error(BT_ERR_DIMENSION_MISMATCH, "Constant matrix view size overflows addressable index range.");
      }
    }
  }
  double operator()(std::int64_t r, std::int64_t c) const noexcept {
    return data[c * stride + r];
  }
};

struct MatMut {
  double* data = nullptr;
  std::int64_t nrow = 0;
  std::int64_t ncol = 0;
  std::int64_t stride = 0;

  explicit MatMut(const bt_matrix_mut_v1& v)
      : data(v.data), nrow(v.nrow), ncol(v.ncol), stride(v.col_stride) {
    if (nrow < 0 || ncol < 0 || stride < nrow || (nrow > 0 && ncol > 0 && !data)) {
      throw Error(BT_ERR_INVALID_ARGUMENT, "Invalid mutable matrix view.");
    }
    if (ncol > 0 && stride > 0) {
      constexpr std::uint64_t kMaxIndex = static_cast<std::uint64_t>(std::numeric_limits<std::ptrdiff_t>::max());
      if (static_cast<std::uint64_t>(ncol) > kMaxIndex / static_cast<std::uint64_t>(stride)) {
        throw Error(BT_ERR_DIMENSION_MISMATCH, "Mutable matrix view size overflows addressable index range.");
      }
    }
  }
  double& operator()(std::int64_t r, std::int64_t c) const noexcept {
    return data[c * stride + r];
  }
};

// See `log_sum_exp()` for the two-term identity.
inline double logaddexp(double a, double b) noexcept {
  if (a == -kInf) return b;
  if (b == -kInf) return a;
  if (a > b) return a + std::log1p(std::exp(b - a));
  return b + std::log1p(std::exp(a - b));
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Sum of masses on the log scale
//'
//' Combines log contributions. The allocation convolution uses the
//' two-term form `logaddexp()`.
//'
//' @section Model and estimand of a log sum:
//' For finite log masses \eqn{x_i} or \eqn{-\infty} for zero, compute
//' \eqn{\log\sum_i e^{x_i}}. This uses the ordinary sum and natural
//' logarithm (base R `sum` and `log`), with no probability normalization.
//'
//' @section Derivation:
//' 1. Set `hi` to \eqn{h=\max_i x_i}. Factor out \eqn{e^h} to give
//'    \deqn{h+\log\sum_i e^{x_i-h}.}
//' 2. For two masses `a` and `b`, one scaled term is one, so add
//'    \eqn{\log(1+\exp(-|a-b|))} to the larger log mass using `log1p`.
//'
//' @section What must not change:
//' * The empty or all-zero sum has log mass \eqn{-\infty}.
//'   Remove zero terms before subtracting infinities.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * Exact: `maths/checks/gaussian-scores.wl`
//' * Numerical: `maths/checks/gaussian-helpers.cpp`
//'
//' @param x Log masses.
//' @return Natural log of the sum of the masses.
//' @noRd
inline double log_sum_exp(std::span<const double> x) noexcept {
  double hi = -kInf;
  for (double v : x) {
    if (v > hi) hi = v;
  }
  if (!std::isfinite(hi)) return hi;
  double sum = 0.0;
  for (double v : x) {
    if (v > -kInf) sum += std::exp(v - hi);
  }
  return hi + std::log(sum);
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Logistic probability and its logarithm
//'
//' The bridge solver uses both forms for relative weights.
//'
//' @section Model and estimand of a logistic weight:
//' For a Bernoulli event with log odds \eqn{x}, return its probability
//' \eqn{p} or \eqn{\log p} as in the unit logistic CDF (stats `Logistic`).
//'
//' @section Derivation:
//' 1. Solve \eqn{x=\log[p/(1-p)]} to obtain
//'    \deqn{p=(1+e^{-x})^{-1}=e^x/(1+e^x).}
//' 2. Use the first form for nonnegative `x` and the second otherwise.
//'    `log_logistic()` returns \eqn{-\log(1+e^{-x})} or
//'    \eqn{x-\log(1+e^x)} respectively, using `log1p`.
//'
//' @section What must not change:
//' * Compute the log probability before the probability can round to zero.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * Exact: `maths/checks/gaussian-scores.wl`
//' * Numerical: `maths/checks/gaussian-helpers.cpp`
//'
//' @param x Log odds.
//' @return Probability of the event.
//' @noRd
inline double logistic(double x) noexcept {
  if (x >= 0.0) {
    const double e = std::exp(-x);
    return 1.0 / (1.0 + e);
  }
  const double e = std::exp(x);
  return e / (1.0 + e);
}

// See `logistic()` for the log probability.
inline double log_logistic(double x) noexcept {
  if (x >= 0.0) return -std::log1p(std::exp(-x));
  return x - std::log1p(std::exp(x));
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Standard normal probability and density
//'
//' Shared scalar helpers for normal probabilities and log densities.
//'
//' @section Model and estimand of the normal functions:
//' For \eqn{Z\sim N(0,1)}, compute \eqn{\Pr(Z\le x)} and
//' \eqn{\log\varphi(x)} for standard normal density \eqn{\varphi}
//' (stats `Normal`).
//'
//' @section Derivation:
//' 1. In the lower tail integral set \eqn{t=-z/\sqrt{2}}. Reversing
//'    the limits and including the Jacobian gives
//'    \deqn{\Phi(x)=\frac{1}{\sqrt{\pi}}\int_{-x/\sqrt{2}}^\infty e^{-t^2}\,dt=\tfrac12\mathrm{erfc}(-x/\sqrt{2}).}
//'    `kInvSqrt2` is the scale of the argument.
//' 2. Taking logs of the integrand in the original coordinates gives
//'    `normal_log_pdf()` as \eqn{-(\log(2\pi)+x^2)/2}, using `kLog2Pi`.
//'
//' @section What must not change:
//' * Keep the lower tail and the density normalizer.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * Exact: `maths/checks/gaussian-scores.wl`
//' * Numerical: `maths/checks/gaussian-helpers.cpp`
//'
//' @param x Standardized argument.
//' @return Lower tail probability.
//' @noRd
inline double normal_cdf(double x) noexcept {
  return 0.5 * std::erfc(-x * kInvSqrt2);
}

// See `normal_cdf()` for the standard normal log density.
inline double normal_log_pdf(double x) noexcept {
  return -0.5 * (kLog2Pi + x * x);
}

// Scale-invariant column-major lower Cholesky with optional PSD tolerance
// for zero-variance directions.
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Lower covariance factor
//'
//' Used by `api_cholesky_lower()` and `api_project_gaussian_batch()`.
//'
//' @section Model and estimand of the covariance factor:
//' For a covariance matrix \eqn{V}, find lower triangular \eqn{L} with
//' nonnegative diagonal such that \eqn{LL^\top=V}, the transpose convention
//' of base R `chol`. Then \eqn{Lz} for \eqn{z\sim N(0,I)} has covariance
//' \eqn{V}, including degenerate directions when allowed.
//'
//' @section Derivation:
//' 1. Equating entries for \eqn{i\ge j}, subtract previously formed columns
//'    from `sym` to leave `z` equal to
//'    \deqn{V_{ij}-\sum_{k<j} L_{ik}L_{jk}=L_{ij}L_{jj}.}
//' 2. Take the positive square root on the diagonal, otherwise divide by
//'    `lower(j,j)`. With `allow_singular`, pivots within `global_tol`
//'    \eqn{=64n\epsilon\max_i|V_{ii}|} of zero are set to zero.
//'    Positive semidefiniteness then requires the remaining entries of
//'    that residual column to vanish, checked to the same scale.
//'
//' @section What must not change:
//' * Preserve the factor orientation. A zero pivot permits no residual
//'   covariance. The tolerance scales with the covariance units.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * Exact: `maths/checks/gaussian.wl`
//' * Numerical: `maths/checks/gaussian-helpers.cpp`
//'
//' @param sym Symmetric input, lower triangle read.
//' @param allow_singular Whether zero conditional variances are allowed.
//' @param lower Destination for the lower triangle with zeros above it.
//' @return Writes the factor or reports an invalid matrix.
//' @noRd
inline void cholesky_lower(const MatConst& sym, bool allow_singular, MatMut& lower) {
  if (sym.nrow != sym.ncol || lower.nrow != sym.nrow || lower.ncol != sym.ncol) {
    throw Error(BT_ERR_DIMENSION_MISMATCH, "Cholesky requires matching square matrices.");
  }
  const std::int64_t n = sym.nrow;
  for (std::int64_t c = 0; c < n; ++c) {
    for (std::int64_t r = 0; r < n; ++r) lower(r, c) = 0.0;
  }
  double max_diag = 0.0;
  for (std::int64_t i = 0; i < n; ++i) {
    const double d = sym(i, i);
    if (!std::isfinite(d)) {
      throw Error(BT_ERR_DOMAIN, "Nonfinite diagonal entry in symmetric matrix.", i, i);
    }
    max_diag = std::max(max_diag, std::abs(d));
  }
  const double eps = std::numeric_limits<double>::epsilon();
  const double global_tol = 64.0 * static_cast<double>(n) * eps * max_diag;
  for (std::int64_t i = 0; i < n; ++i) {
    for (std::int64_t j = 0; j <= i; ++j) {
      double z = sym(i, j);
      if (!std::isfinite(z)) {
        throw Error(BT_ERR_DOMAIN, "Nonfinite entry in symmetric matrix.", i, j);
      }
      for (std::int64_t k = 0; k < j; ++k) z -= lower(i, k) * lower(j, k);
      if (j == i) {
        if (allow_singular && std::abs(z) <= global_tol) {
          lower(i, i) = 0.0;
        } else if (!(z > 0.0)) {
          throw Error(BT_ERR_DOMAIN, "Matrix is not positive semidefinite.", i, i);
        } else {
          lower(i, i) = std::sqrt(z);
        }
      } else if (lower(j, j) > 0.0) {
        lower(i, j) = z / lower(j, j);
      } else {
        const double scale = std::max(
            max_diag,
            std::sqrt(std::max(0.0, sym(i, i)) * std::max(0.0, sym(j, j))));
        if (std::abs(z) > 64.0 * static_cast<double>(n) * eps * scale) {
          throw Error(BT_ERR_DOMAIN, "Inconsistent zero conditional variance in covariance.", i, j);
        }
        lower(i, j) = 0.0;
      }
    }
  }
}

// Reflected bounded Gaussian KDE (single-pass boundary reflection).
inline void reflect_kde(std::span<const double> x, double lo, double hi, double bw,
                        std::span<const double> eval_x, std::span<double> out_y) {
  if (x.empty() || !(bw > 0.0) || !std::isfinite(bw) || eval_x.size() != out_y.size()) {
    throw Error(BT_ERR_INVALID_ARGUMENT, "Invalid reflected KDE inputs.");
  }
  if (std::isnan(lo) || std::isnan(hi) || lo > hi) {
    throw Error(BT_ERR_DOMAIN, "Invalid reflected KDE support bounds.");
  }
  for (std::size_t i = 0; i < x.size(); ++i) {
    if (!std::isfinite(x[i])) {
      throw Error(BT_ERR_DOMAIN, "Reflected KDE samples must be finite.", static_cast<std::int64_t>(i));
    }
  }
  const double inv_bw = 1.0 / bw;
  const double norm = 1.0 / (static_cast<double>(x.size()) * bw * std::sqrt(2.0 * kPi));
  const bool finite_lo = std::isfinite(lo);
  const bool finite_hi = std::isfinite(hi);
  for (std::size_t j = 0; j < eval_x.size(); ++j) {
    const double t = eval_x[j];
    if (std::isnan(t)) {
      throw Error(BT_ERR_DOMAIN, "Reflected KDE evaluation points must not be NaN.", static_cast<std::int64_t>(j));
    }
    if (!std::isfinite(t) || (finite_lo && t < lo) || (finite_hi && t > hi)) {
      out_y[j] = 0.0;
      continue;
    }
    double sum = 0.0;
    for (double xi : x) {
      const double u0 = (t - xi) * inv_bw;
      sum += std::exp(-0.5 * u0 * u0);
      if (finite_lo) {
        const double u1 = (t - (2.0 * lo - xi)) * inv_bw;
        sum += std::exp(-0.5 * u1 * u1);
      }
      if (finite_hi) {
        const double u2 = (t - (2.0 * hi - xi)) * inv_bw;
        sum += std::exp(-0.5 * u2 * u2);
      }
    }
    out_y[j] = sum * norm;
  }
}

// Row echelon form of `a` (d x k, by row) with the same row span, in place, and its rank. `error` bounds the rounding error of each entry,
// and an entry within its bound is zero. Entries without an error thus keep every contrast that they have, whatever its size. The largest
// entry is the pivot, so that the rows are far from dependent.
inline int echelon_rows(std::vector<double>& a, std::vector<double>& error, const int d, const int k) {
  constexpr double eps = std::numeric_limits<double>::epsilon();
  const auto width = static_cast<std::size_t>(k);
  std::vector<char> used(width, 0);
  // The pivots are then larger than their bounds.
  for (std::size_t cell = 0; cell < static_cast<std::size_t>(d) * width; ++cell) if (std::fabs(a[cell]) <= error[cell]) {
    error[cell] += std::fabs(a[cell]);
    a[cell] = 0.;
  }
  int rank = 0;
  for (; rank < std::min(d, k); ++rank) {
    int row = -1, column = -1;
    double best = 0.;
    for (int i = rank; i < d; ++i) for (int q = 0; q < k; ++q) if (!used[q]) {
      const double x = std::fabs(a[i * width + q]);
      if (x > best) {
        best = x;
        row = i;
        column = q;
      }
    }
    if (row < 0) break;
    used[column] = 1;
    double *p = &a[rank * width], *pe = &error[rank * width];
    if (row != rank) {
      std::swap_ranges(p, p + k, &a[row * width]);
      std::swap_ranges(pe, pe + k, &error[row * width]);
    }
    for (int i = rank + 1; i < d; ++i) {
      double *x = &a[i * width], *xe = &error[i * width];
      if (x[column] == 0. && xe[column] == 0.) continue;
      const double f = x[column] / p[column];
      const double fe = (std::fabs(std::fma(f, p[column], -x[column])) + xe[column] + std::fabs(f) * pe[column]) /
        (std::fabs(p[column]) - pe[column]);
      for (int q = 0; q < k; ++q) if (!used[q]) {
        const double product = f * p[q], sum = x[q] - product, moved = sum - x[q];
        // the errors of the product and the sum, which are zero for equal rows
        const double lost = std::fabs(std::fma(f, p[q], -product)) + std::fabs((x[q] - (sum - moved)) - (product + moved));
        xe[q] = (xe[q] + lost + fe * std::fabs(p[q]) + std::fabs(f) * pe[q] + fe * pe[q]) * (1. + 4. * eps);
        if (std::fabs(sum) <= xe[q]) {
          // The entry is zero, or nearly so within twice its bound.
          xe[q] += std::fabs(sum);
          x[q] = 0.;
        } else x[q] = sum;
      }
      x[column] = 0.;
    }
  }
  return rank;
}

// Append `v` (length k) to the `kept` orthonormal rows of `basis`, unless it is zero or depends on them.
inline bool append_orthonormal(std::vector<double>& basis, const int kept, std::vector<double>& v, const int k) {
  double full = 0.;
  for (const double x : v) full = std::max(full, std::fabs(x));
  if (!(full > 0.)) return false;
  double size = 0.;
  for (double& x : v) {
    x /= full;
    size += x * x;
  }
  for (int pass = 0; pass < 2; ++pass) for (int o = 0; o < kept; ++o) {
    const double* b = &basis[o * static_cast<std::size_t>(k)];
    double shared = 0.;
    for (int q = 0; q < k; ++q) shared += v[q] * b[q];
    for (int q = 0; q < k; ++q) v[q] -= shared * b[q];
  }
  double left = 0.;
  for (const double x : v) left += x * x;
  if (left <= 1e-26 * size) return false;
  for (int q = 0; q < k; ++q) basis[kept * static_cast<std::size_t>(k) + q] = v[q] / std::sqrt(left);
  return true;
}

}  // namespace bt

#endif  // BAYESTOOLS_CPP20_HPP
