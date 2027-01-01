#ifndef BAYESTOOLS_DELETED_ROWS_H
#define BAYESTOOLS_DELETED_ROWS_H

#include "group_quadrature.h"
#include "row_families.h"

// Log density of a row given the other rows, averaged over one normal effect
// of all rows. See `bt_deleted_loglik()` in R for the integrals and the rule.
namespace bt {
namespace deleted {

// The rows of one call at the parameters of one draw. 'x' has the parameters
// besides the location by rows: logarithms, or thresholds.
class Rows {
public:
  // Laws of `bt_rows()` come first, then those of `bt_latent_gaussian()`.
  Rows(int law, const double* y, const double* size, std::size_t n, std::size_t m) : y_(y), size_(size), n_(n), m_(m), x(n*(m + 1), 0.) {
    if (law < 1 || law > static_cast<int>(rows::kLaws) + 5) throw std::domain_error("Invalid likelihood.");
    latent_ = law > static_cast<int>(rows::kLaws);
    if (latent_) {
      family_ = static_cast<reduced::Family>(law - static_cast<int>(rows::kLaws));
      return;
    }
    law_ = static_cast<rows::Law>(law);
    data_.assign(rows::Data::kHeader + 2*(m + 1), 0.);
    data_[0] = law;
    data_[1] = static_cast<double>(n);
    data_[2] = static_cast<double>(m + 1);
    const bool ordered = law_ == rows::Law::kCumulativeLogit || law_ == rows::Law::kCumulativeProbit;
    for (std::size_t j = 1; j <= m; ++j) data_[rows::Data::kHeader + j] = ordered && j > 1 ? 0. : 1.;
    data_.insert(data_.end(), y, y + n);
    data_.insert(data_.end(), size, size + n);
    data_.insert(data_.end(), n, 0.);
    rows_.emplace_back(data_.data(), data_.size());
  }

  // Terms of the log likelihood of every row at the locations 'eta'
  void values(const double* eta, double* out) {
    if (latent_) {
      for (std::size_t i = 0; i < n_; ++i) out[i] = reduced::row_log_likelihood(family_, y_[i], size_[i], eta[i], sd(i), shape_[i]);
      return;
    }
    for (std::size_t i = 0; i < n_; ++i) {
      x[i*(m_ + 1)] = eta[i];
      out[i] = rows::log_density(rows_[0], i, &x[i*(m_ + 1)]);
    }
  }

  // The remaining terms of row i
  double rest(std::size_t i) const {
    if (latent_) return reduced::row_constant(family_, y_[i], size_[i]) + reduced::row_shape(family_, y_[i], sd(i), shape_[i]);
    return rows::constant(law_, y_[i], size_[i]);
  }

  // The parameters of a draw are complete.
  void update() {
    if (!latent_) return;
    shape_.clear();
    for (std::size_t i = 0; i < n_; ++i) {
      const std::size_t last = i*(m_ + 1) + m_;
      shape_.emplace_back(family_ == reduced::Family::kNegBinomial || family_ == reduced::Family::kStudent ? std::exp(x[last]) : 1.);
    }
  }

  // The scale on which the density of row i changes with its location
  double unit(std::size_t i) const {
    if (latent_ ? family_ == reduced::Family::kStudent : law_ == rows::Law::kGaussian || law_ == rows::Law::kStudent) return sd(i);
    if (!latent_ && (law_ == rows::Law::kCumulativeLogit || law_ == rows::Law::kCumulativeProbit)) return std::exp(-x[i*(m_ + 1) + 1]);
    return 1.;
  }

private:
  double sd(std::size_t i) const { return m_ > 1 || !latent_ ? std::exp(x[i*(m_ + 1) + 1]) : 1.; }

  const double *y_, *size_;
  std::size_t n_, m_;
  bool latent_ = false;
  reduced::Family family_ = reduced::Family::kPoisson;
  rows::Law law_ = rows::Law::kGaussian;
  std::vector<double> data_;
  std::vector<rows::Data> rows_;
  std::vector<reduced::Shape> shape_;

public:
  std::vector<double> x;
};

// The sums of all rows ('total') and of all rows but one, from their terms
inline void sums(const std::vector<double>& term, const int* own, std::size_t size, double* out) {
  double total = 0.;
  for (double v : term) total += v;
  out[0] = total;
  for (std::size_t k = 0; k < size; ++k) {
    const std::size_t i = own[k] - 1;
    if (std::isfinite(total)) {
      out[k + 1] = total - term[i];
    } else {
      out[k + 1] = 0.;
      for (std::size_t j = 0; j < term.size(); ++j) if (j != i) out[k + 1] += term[j];
    }
  }
}

}  // namespace deleted
}  // namespace bt
#endif
