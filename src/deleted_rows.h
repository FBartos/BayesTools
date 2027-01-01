#ifndef BAYESTOOLS_DELETED_ROWS_H
#define BAYESTOOLS_DELETED_ROWS_H

#include "group_quadrature.h"
#include "row_families.h"

#include <limits>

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

  // The scale on which the density of row i changes with its location.
  // 'total' is the log of the number of trials of all rows, at least one.
  double unit(std::size_t i, double total) const {
    if (latent_) {
      if (family_ == reduced::Family::kProbit) return 1./std::sqrt(2.*total);
      return family_ == reduced::Family::kStudent ? sd(i) : 1.;
    }
    const double second = m_ ? x[i*(m_ + 1) + 1] : 0.;
    switch (law_) {
    case rows::Law::kGaussian: case rows::Law::kStudent: return std::exp(second);
    case rows::Law::kCumulativeLogit: case rows::Law::kCumulativeProbit: return std::exp(-second);
    case rows::Law::kInverseGaussian: return std::min(1., std::sqrt(y_[i])*std::exp(-.5*second));
    case rows::Law::kCloglog: return 1./total;
    default: return 1.;
    }
  }

  // The location at which the density of row i peaks, for families whose
  // products can have several modes. NaN without a peak.
  double peak(std::size_t i) const {
    const double none = std::numeric_limits<double>::quiet_NaN();
    if (latent_) return family_ == reduced::Family::kStudent ? y_[i] : none;
    switch (law_) {
    case rows::Law::kStudent: return y_[i];
    case rows::Law::kInverseGaussian: return std::log(y_[i]);
    case rows::Law::kBeta: return y_[i] - size_[i];
    case rows::Law::kBetaBinomial: return y_[i] > 0. && y_[i] < size_[i] ? std::log(y_[i]/(size_[i] - y_[i])) : none;
    case rows::Law::kZeroInflatedPoisson: case rows::Law::kZeroInflatedNegBinomial: case rows::Law::kHurdleNegBinomial:
      return y_[i] > 0. ? std::log(y_[i]) : none;
    default: return none;
    }
  }

  bool several_modes() const {
    if (latent_) return family_ == reduced::Family::kStudent;
    return law_ == rows::Law::kStudent || law_ == rows::Law::kInverseGaussian || law_ == rows::Law::kBeta || law_ == rows::Law::kBetaBinomial ||
      law_ == rows::Law::kZeroInflatedPoisson || law_ == rows::Law::kZeroInflatedNegBinomial || law_ == rows::Law::kHurdleNegBinomial;
  }

  bool student() const { return latent_ ? family_ == reduced::Family::kStudent : law_ == rows::Law::kStudent; }

  // The highest power of the exponential of a location in the mean, its square and the variance of a row, zero without a log link
  double power() const {
    if (latent_) return family_ == reduced::Family::kPoisson || family_ == reduced::Family::kNegBinomial ? 2. : 0.;
    if (law_ == rows::Law::kInverseGaussian) return 3.;
    return law_ == rows::Law::kNegBinomial || law_ == rows::Law::kGamma ||
      (law_ >= rows::Law::kZeroInflatedPoisson && law_ <= rows::Law::kHurdleNegBinomial) ? 2. : 0.;
  }

  // Poisson and logit rows have terms y*eta - size*g(exp(eta)). Exponentials
  // at equidistant nodes are products, without a call per node.
  bool exponential() const { return latent_ && (family_ == reduced::Family::kPoisson || family_ == reduced::Family::kLogit); }
  bool poisson() const { return family_ == reduced::Family::kPoisson; }
  double response(std::size_t i) const { return y_[i]; }
  double trials(std::size_t i) const { return size_[i]; }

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
    // A difference of large terms has no digits.
    if (term[i] > -1e6 && std::isfinite(total)) {
      out[k + 1] = total - term[i];
    } else {
      out[k + 1] = 0.;
      for (std::size_t j = 0; j < term.size(); ++j) if (j != i) out[k + 1] += term[j];
    }
  }
}

// The integrands of one draw: the log likelihood of all rows, or of all rows
// but one, with the kernel -z^2/2 of the effect
class Integrand {
public:
  Integrand(Rows& rows, const int* own, std::size_t count, std::size_t n) :
    rows_(rows), own_(own), count_(count), n_(n), eta_(n), term_(n), level_(n), up_(n), down_(n) {}

  // The locations c + M z of a draw
  void set(const double* c, const double* M) { c_ = c; M_ = M; }

  // Log integrand of all rows
  double joint(double z) {
    for (std::size_t i = 0; i < n_; ++i) eta_[i] = c_[i] + M_[i]*z;
    rows_.values(eta_.data(), term_.data());
    double sum = -.5*z*z;
    for (double v : term_) sum += v;
    return sum;
  }

  // Slope and negative curvature of the joint log integrand, whose value at z is 'middle'
  void derivatives(double z, double middle, double h, double& slope, double& precision) {
    if (rows_.exponential()) {
      slope = -z;
      precision = 1.;
      for (std::size_t i = 0; i < n_; ++i) {
        const double e = std::exp(c_[i] + M_[i]*z), p = rows_.poisson() ? e : e < 1e300 ? e/(1. + e) : 1.;
        const double size = rows_.poisson() ? 1. : rows_.trials(i);
        slope += M_[i]*(rows_.response(i) - size*p);
        precision += M_[i]*M_[i]*size*(rows_.poisson() ? p : p*(1. - p));
      }
      return;
    }
    const double below = joint(z - h), above = joint(z + h);
    slope = (above - below)/(2.*h);
    precision = (2.*middle - below - above)/(h*h);
  }

  // Nodes from a + k h on continue from the exponentials at a.
  void begin(double a, double h) {
    if (!rows_.exponential()) return;
    first_.resize(n_);
    linear_ = across_ = 0.;
    for (std::size_t i = 0; i < n_; ++i) {
      first_[i] = std::exp(c_[i] + M_[i]*a);
      up_[i] = std::exp(M_[i]*h);
      down_[i] = 1./up_[i];
      linear_ += rows_.response(i)*c_[i];
      across_ += rows_.response(i)*M_[i];
    }
  }
  void side() { if (rows_.exponential()) level_ = first_; }

  // All integrands at the next node z in direction -1 or 1, or at the first node
  void next(double z, int direction, double* out) {
    bool fast = rows_.exponential();
    if (fast) {
      const double* ratio = direction > 0 ? up_.data() : down_.data();
      if (direction) for (std::size_t i = 0; i < n_; ++i) level_[i] *= ratio[i];
      double total = linear_ + across_*z;
      if (rows_.poisson()) {
        double sum = 0.;
        for (std::size_t i = 0; i < n_; ++i) sum += level_[i];
        total -= sum;
      } else {
        double product = 1.;
        for (std::size_t i = 0; i < n_; ++i) {
          const double v = 1. + level_[i], size = rows_.trials(i);
          if (size == 1. && v < 1e100) {
            product *= v;
            if (product > 1e200) { total -= std::log(product); product = 1.; }
          } else total -= size*std::log1p(level_[i]);
        }
        total -= std::log(product);
      }
      out[0] = total;
      fast = std::isfinite(total);
      for (std::size_t k = 0; fast && k < count_; ++k) {
        const std::size_t i = own_[k] - 1;
        const double term = rows_.response(i)*(c_[i] + M_[i]*z) - (rows_.poisson() ? level_[i] : rows_.trials(i)*std::log1p(level_[i]));
        out[k + 1] = total - term;
        fast = term > -1e6;
      }
    }
    if (!fast) {
      for (std::size_t i = 0; i < n_; ++i) eta_[i] = c_[i] + M_[i]*z;
      rows_.values(eta_.data(), term_.data());
      sums(term_, own_, count_, out);
    }
    for (std::size_t k = 0; k <= count_; ++k) out[k] -= .5*z*z;
  }

private:
  Rows& rows_;
  const int* own_;
  std::size_t count_, n_;
  const double *c_ = nullptr, *M_ = nullptr;
  double linear_ = 0., across_ = 0.;
  std::vector<double> eta_, term_, level_, up_, down_, first_;
};

}  // namespace deleted
}  // namespace bt
#endif
