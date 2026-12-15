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

inline double logaddexp(double a, double b) noexcept {
  if (a == -kInf) return b;
  if (b == -kInf) return a;
  if (a > b) return a + std::log1p(std::exp(b - a));
  return b + std::log1p(std::exp(a - b));
}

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

inline double logistic(double x) noexcept {
  if (x >= 0.0) {
    const double e = std::exp(-x);
    return 1.0 / (1.0 + e);
  }
  const double e = std::exp(x);
  return e / (1.0 + e);
}

inline double log_logistic(double x) noexcept {
  if (x >= 0.0) return -std::log1p(std::exp(-x));
  return x - std::log1p(std::exp(x));
}

inline double normal_cdf(double x) noexcept {
  return 0.5 * std::erfc(-x * kInvSqrt2);
}

inline double normal_log_pdf(double x) noexcept {
  return -0.5 * (kLog2Pi + x * x);
}

// Scale-invariant column-major lower Cholesky with optional PSD tolerance
// for zero-variance directions.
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

}  // namespace bt

#endif  // BAYESTOOLS_CPP20_HPP
