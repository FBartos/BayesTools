#ifndef BAYESTOOLS_DELETED_ROWS_H
#define BAYESTOOLS_DELETED_ROWS_H

#include "group_quadrature.h"
#include "row_families.h"
#include "vector_math.h"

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
    for (std::size_t i = 0; i < n_; ++i) out[i] = value(i, eta[i]);
  }
  double value(std::size_t i, double eta) {
    if (latent_) return reduced::row_log_likelihood(family_, y_[i], size_[i], eta, sd_[i], shape_[i]);
    x[i*(m_ + 1)] = eta;
    return rows::log_density(rows_[0], i, &x[i*(m_ + 1)]);
  }

  // The remaining terms of row i
  double rest(std::size_t i) const {
    if (latent_) return reduced::row_constant(family_, y_[i], size_[i]) + reduced::row_shape(family_, y_[i], sd_[i], shape_[i]);
    return rows::constant(law_, y_[i], size_[i]);
  }

  // The parameters of a draw are complete. They are 'common' if all rows have those of the first.
  void update(bool common) {
    if (!latent_) return;
    shape_.clear();
    sd_.clear();
    for (std::size_t i = 0; i < n_; ++i) {
      const double* own = &x[i*(m_ + 1)];
      const bool copy = common && i;
      sd_.push_back(copy ? sd_[0] : m_ > 1 ? std::exp(own[1]) : 1.);
      shape_.push_back(copy ? shape_[0] : reduced::Shape(m_ ? std::exp(own[m_]) : 1.));
    }
  }

  // The families whose row i has the log likelihood
  //   a eta + constant - sum_j w_j g_j(exp(p_j + q_j eta)),  g_j(u) = u or log(1 + u),
  // with these terms in the order of kinds(): a sum of exponentials, of logarithms with weight one, or with other weights.
  // Other functions g of u are kOther, see others(). Student rows have one term with u = (y - eta)^2/(sd^2 nu).
  enum class Kind { kExponential, kLogOne, kLog, kOther };
  struct Term { std::size_t row; int role; Kind kind; };
  std::vector<Term> terms() const {
    std::vector<Term> out;
    const auto add = [&](std::size_t i, int role, Kind kind) { out.push_back({i, role, kind}); };
    for (std::size_t i = 0; i < n_; ++i) {
      if (latent_) {
        if (family_ == reduced::Family::kPoisson) add(i, 0, Kind::kExponential);
        else if (family_ == reduced::Family::kLogit) add(i, 0, size_[i] == 1. ? Kind::kLogOne : Kind::kLog);
        else if (family_ != reduced::Family::kProbit) add(i, 0, Kind::kLog);
      } else if (law_ == rows::Law::kNegBinomial || law_ == rows::Law::kStudent) {
        add(i, 0, Kind::kLog);
      } else if (law_ == rows::Law::kGamma || law_ == rows::Law::kInverseGaussian) {
        add(i, 0, Kind::kExponential);
        if (law_ == rows::Law::kInverseGaussian) add(i, 1, Kind::kExponential);
      } else if (law_ == rows::Law::kCumulativeLogit) {
        if (y_[i] < m_) add(i, 0, Kind::kLogOne);
        if (y_[i] > 1.) add(i, 1, Kind::kLogOne);
      } else if (law_ == rows::Law::kBeta || law_ == rows::Law::kBetaBinomial) {
        add(i, 1, Kind::kOther);
      } else if (law_ == rows::Law::kCloglog) {
        if (y_[i] < size_[i]) add(i, 0, Kind::kExponential);
        if (y_[i] > 0.) add(i, 1, Kind::kOther);
      } else if (law_ >= rows::Law::kZeroInflatedPoisson && law_ <= rows::Law::kHurdleNegBinomial) {
        const bool hurdle = law_ == rows::Law::kHurdlePoisson || law_ == rows::Law::kHurdleNegBinomial;
        if (y_[i] > 0.) add(i, 0, shape() ? Kind::kLog : Kind::kExponential);
        if (hurdle == (y_[i] > 0.)) add(i, 1, Kind::kOther);
      }
    }
    std::stable_sort(out.begin(), out.end(), [](const Term& a, const Term& b) { return a.kind < b.kind; });
    return out;
  }
  // The slope a of row i
  double linear(std::size_t i) const {
    if (latent_) return family_ == reduced::Family::kStudent ? 0. : y_[i];
    if (law_ == rows::Law::kGamma) return -std::exp(x[i*(m_ + 1) + 1]);
    return law_ == rows::Law::kNegBinomial || (law_ >= rows::Law::kZeroInflatedPoisson && law_ <= rows::Law::kHurdleNegBinomial) ? y_[i] : 0.;
  }
  // The parameters of a term of the kind kOther. Without a valid range of its function it is not used.
  bool other(std::size_t i, double* own) const {
    const double* at = &x[i*(m_ + 1)];
    if (law_ == rows::Law::kBeta || law_ == rows::Law::kBetaBinomial) {
      const bool beta = law_ == rows::Law::kBeta;
      own[0] = std::exp(at[1]);
      own[1] = beta ? y_[i] - size_[i] : y_[i];
      own[2] = beta ? 0. : size_[i] - y_[i];
      return own[0] > 1e-8 && own[0] < (beta ? 1e8 : 1e4);
    }
    own[0] = shape() ? std::exp(at[1]) : 0.;
    if (law_ == rows::Law::kZeroInflatedPoisson || law_ == rows::Law::kZeroInflatedNegBinomial) {
      own[1] = std::exp(at[m_]);
      own[2] = -std::expm1(at[m_]);
    }
    return true;
  }
  // The functions g at u of 'n' terms of the kind kOther with the parameters 'own', which have n values each. With a = p0 u/(1 + u),
  // b = p0/(1 + u), and v = p0 log(1 + u), or v = u for Poisson counts:
  //   beta           log Gamma(a) + log Gamma(b) - a p1
  //   beta-binomial  log Gamma(a) - log Gamma(a + p1) + log Gamma(b) - log Gamma(b + p2)
  //   no count       -log(p1 + p2 exp(-v))
  //   others         log(1 - exp(-v))
  void others(const double* u, const double* own, std::size_t n, double* out) const {
    using vec::Real;
    const auto apply = [&](auto f) {
      std::size_t j = 0;
      for (; j + vec::kLanes <= n; j += vec::kLanes) vec::store(f(vec::load(u + j), vec::load(own + j), vec::load(own + n + j), vec::load(own + 2*n + j)), out + j);
      if (j < n) {
        double result[vec::kLanes];
        vec::store(f(vec::all(u[j]), vec::all(own[j]), vec::all(own[n + j]), vec::all(own[2*n + j])), result);
        out[j] = result[0];
      }
    };
    const bool shape = this->shape();
    const auto rate = [shape](Real u, Real size) { return shape ? size*vec::log1p(u) : u; };
    switch (law_) {
    case rows::Law::kBeta:
      return apply([](Real u, Real size, Real y, Real) {
        const Real b = size/(1. + u), a = b*u;
        return vec::stirling(a + 8.) + vec::stirling(b + 8.) - vec::log(vec::rising(a)*vec::rising(b)) - a*y;
      });
    case rows::Law::kBetaBinomial:
      return apply([](Real u, Real size, Real y, Real rest) {
        const Real b = size/(1. + u), a = b*u;
        return vec::stirling(a + 8.) - vec::stirling(a + y + 8.) + vec::stirling(b + 8.) - vec::stirling(b + rest + 8.) +
          vec::log(vec::rising(a + y)/vec::rising(a)*(vec::rising(b + rest)/vec::rising(b)));
      });
    case rows::Law::kZeroInflatedPoisson: case rows::Law::kZeroInflatedNegBinomial:
      return apply([rate](Real u, Real size, Real yes, Real no) {
        const Real v = rate(u, size);
        return -vec::log(yes + no*vec::exp(-vec::select(reinterpret_cast<vec::Whole>(v > 700.), vec::all(700.), v)));
      });
    default:
      return apply([rate](Real u, Real size, Real, Real) { return vec::log(vec::complement(rate(u, size))); });
    }
  }

  // A bound of the slope of the log density of row i in its location times 'sign', at all locations from 'eta' on in the direction 'sign',
  // for families with several modes. See `bt_deleted_loglik()` in R.
  double rise(std::size_t i, double eta, double sign) const {
    const double y = y_[i], *at = &x[i*(m_ + 1)];
    switch (law_) {
    case rows::Law::kInverseGaussian: {
      const double ratio = std::exp(size_[i] - eta), scale = std::exp(at[1])/y;
      return sign > 0. ? scale*std::max(0., ratio*(ratio - 1.)) : ratio < 1. ? .25*scale : 0.;
    }
    case rows::Law::kBeta: {
      const double ahead = sign*(y - size_[i] - eta);
      return .25*std::exp(at[1])*std::max(0., ahead) + (sign*eta < 0. ? 1. : 0.);
    }
    case rows::Law::kBetaBinomial: {
      // 'more' successes, or failures, raise the density in this direction
      const double more = sign > 0. ? y : size_[i] - y, size = std::exp(at[1]);
      if (more == 0. || (more < size_[i] && sign*eta > std::max(0., std::log(more/(size_[i] - more))))) return 0.;
      // The slope has the probability of the other outcome as a factor, which falls ahead.
      return (1. + size*std::log1p((more - 1.)/size))/(1. + std::exp(sign*eta));
    }
    case rows::Law::kZeroInflatedPoisson: case rows::Law::kZeroInflatedNegBinomial: case rows::Law::kHurdleNegBinomial: {
      const double mean = std::exp(eta), inverse = shape() ? std::exp(-at[1]) : 0., slope = shape() ? y/(1. + mean*inverse) - 1./(1./mean + inverse) : y - mean;
      const bool hurdle = law_ == rows::Law::kHurdleNegBinomial;
      // The truncation at zero adds at most one.
      if (y > 0.) return std::max(0., sign*slope + (hurdle && sign < 0. ? 1. : 0.));
      return hurdle || sign > 0. ? 0. : std::min(-slope, std::log1p(std::exp(-1. - at[m_])));
    }
    default: return HUGE_VAL;
    }
  }
  // The weight w, and p and q of a term. For Student rows u = (p + q eta)^2.
  void term(const Term& own, double& w, double& p, double& q) const {
    const std::size_t i = own.row;
    const double* at = &x[i*(m_ + 1)];
    w = 1.;
    p = 0.;
    q = 1.;
    if (student()) {
      const double nu = latent_ ? shape_[i].value : std::exp(at[2]), scale = 1./((latent_ ? sd_[i] : std::exp(at[1]))*std::sqrt(nu));
      w = .5*(nu + 1.);
      p = y_[i]*scale;
      q = -scale;
      return;
    }
    if (latent_) {
      if (family_ == reduced::Family::kLogit) w = size_[i];
      if (family_ == reduced::Family::kNegBinomial) {
        w = y_[i] + shape_[i].value;
        p = -shape_[i].log;
      }
      return;
    }
    switch (law_) {
    case rows::Law::kNegBinomial:
      w = y_[i] + std::exp(at[1]);
      p = -at[1];
      return;
    case rows::Law::kBeta: case rows::Law::kBetaBinomial: return;
    case rows::Law::kCloglog:
      w = own.role ? -y_[i] : size_[i] - y_[i];
      return;
    case rows::Law::kZeroInflatedPoisson: case rows::Law::kHurdlePoisson: return;
    case rows::Law::kZeroInflatedNegBinomial: case rows::Law::kHurdleNegBinomial:
      if (!own.role) w = y_[i] + std::exp(at[1]);
      p = -at[1];
      return;
    case rows::Law::kGamma:
      w = std::exp(at[1]);
      p = size_[i];
      q = -1.;
      return;
    case rows::Law::kInverseGaussian:
      w = std::exp(at[1])/y_[i]*(own.role ? -1. : .5);
      p = (own.role ? 1. : 2.)*size_[i];
      q = own.role ? -1. : -2.;
      return;
    default: {
      const double disc = std::exp(at[1]);
      const std::size_t k = static_cast<std::size_t>(y_[i]);
      p = (own.role ? 1. : -1.)*disc*at[own.role ? k : k + 1];
      q = own.role ? -disc : disc;
    }
    }
  }

  // The scale on which the density of row i changes with its location.
  // 'total' is the log of the number of trials of all rows, at least one.
  double unit(std::size_t i, double total) const {
    if (latent_) {
      if (family_ == reduced::Family::kProbit) return 1./std::sqrt(2.*total);
      return family_ == reduced::Family::kStudent ? sd_[i] : 1.;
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

  // Without a concave log density, products can have several modes.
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

private:
  // Zero-inflated and hurdle counts with a shape
  bool shape() const { return law_ == rows::Law::kZeroInflatedNegBinomial || law_ == rows::Law::kHurdleNegBinomial; }

  const double *y_, *size_;
  std::size_t n_, m_;
  bool latent_ = false;
  reduced::Family family_ = reduced::Family::kPoisson;
  rows::Law law_ = rows::Law::kGaussian;
  std::vector<double> data_;
  std::vector<rows::Data> rows_;
  std::vector<reduced::Shape> shape_;
  std::vector<double> sd_;

public:
  std::vector<double> x;
};

// The integrands of one draw: the log likelihood of all rows, or of all rows
// but one, with the kernel -z^2/2 of the effect. Families with Rows::terms()
// need one vectorized exponential or logarithm by row and node, or less: the
// exponentials at equidistant nodes are products, and logarithms with weight
// one are the logarithm of a product. Other terms need some more.
class Integrand {
public:
  Integrand(Rows& rows, const int* own, std::size_t count, std::size_t n) :
    rows_(rows), own_(own), count_(count), n_(n), term_(rows.terms()), student_(rows.student()), eta_(n), value_(n), rest_(count), constant_(count), slope_(n), first_term_(n + 1, 0) {
    const std::size_t size = term_.size();
    for (std::vector<double>* x : {&w_, &p_, &q_, &start_, &step_, &level_, &up_, &down_, &log_}) x->resize(size);
    while (ones_ < size && term_[ones_].kind == Rows::Kind::kExponential) ++ones_;
    others_ = ones_;
    while (others_ < size && term_[others_].kind == Rows::Kind::kLogOne) ++others_;
    last_ = others_;
    while (last_ < size && term_[last_].kind == Rows::Kind::kLog) ++last_;
    own_values_.resize(3*(size - last_));
    // the terms of each row
    for (const Rows::Term& x : term_) ++first_term_[x.row + 1];
    for (std::size_t i = 0; i < n; ++i) first_term_[i + 1] += first_term_[i];
    terms_of_.resize(size);
    std::vector<std::size_t> next(first_term_.begin(), first_term_.end() - 1);
    for (std::size_t j = 0; j < size; ++j) terms_of_[next[term_[j].row]++] = j;
    every_ = 8*count > n;
  }

  // The locations c + M z of a draw, and a plausible z
  void set(const double* c, const double* M, double z) {
    c_ = c;
    M_ = M;
    reach_ = HUGE_VAL;
    fast_ = !term_.empty();
    if (!fast_) return;
    double largest = 0., heaviest = 0.;
    linear_ = across_ = 0.;
    for (std::size_t i = 0; i < n_; ++i) {
      slope_[i] = rows_.linear(i);
      linear_ += slope_[i]*c[i];
      across_ += slope_[i]*M[i];
    }
    const double far = std::abs(z) + 12.;
    for (std::size_t j = 0; j < term_.size(); ++j) {
      const std::size_t i = term_[j].row;
      rows_.term(term_[j], w_[j], p_[j], q_[j]);
      start_[j] = p_[j] + q_[j]*c[i];
      step_[j] = q_[j]*M[i];
      heaviest = std::max(heaviest, w_[j]);
      largest = std::max(largest, std::abs(start_[j]) + far*std::abs(step_[j]));
    }
    // Other exponentials are not representable, and larger weights need more digits of the logarithms.
    const double limit = student_ ? 1e100 : last_ < term_.size() ? 200. : 650.;
    fast_ = largest < limit && (student_ || heaviest < 1e9);
    for (std::size_t j = 0; j < term_.size(); ++j) if (step_[j] != 0.) reach_ = std::min(reach_, (limit - std::abs(start_[j]))/std::abs(step_[j]));
    const std::size_t size = term_.size() - last_;
    for (std::size_t j = 0; j < size; ++j) {
      double own[3] = {0., 0., 0.};
      fast_ = rows_.other(term_[last_ + j].row, own) && fast_;
      for (std::size_t k = 0; k < 3; ++k) own_values_[j + k*size] = own[k];
    }
  }

  // Log integrand of all rows
  double joint(double z) {
    if (fast_) {
      if (std::abs(z) > reach_) return -HUGE_VAL;
      levels(z);
      return linear_ + across_*z - sum() - .5*z*z;
    }
    return plain(z) - .5*z*z;
  }

  // Slope and negative curvature of the joint log integrand, whose value at z is 'middle'.
  // joint(z) has to be the last evaluation if the family has terms.
  void derivatives(double z, double middle, double h, double& slope, double& precision) {
    if (!fast_ || last_ < term_.size()) {
      const double below = joint(z - h), above = joint(z + h);
      slope = (above - below)/(2.*h);
      precision = (2.*middle - below - above)/(h*h);
      return;
    }
    slope = across_ - z;
    precision = 1.;
    for (std::size_t j = 0; j < term_.size(); ++j) {
      const double u = level_[j], d = step_[j], w = w_[j];
      if (student_) {
        const double r = start_[j] + d*z, v = 1./(1. + u);
        slope -= 2.*w*d*r*v;
        precision += 2.*w*d*d*(1. - u)*v*v;
      } else {
        const double v = j < ones_ ? 1. : 1./(1. + u), first = w*d*u*v;
        slope -= first;
        precision += first*d*v;
      }
    }
  }

  // The first node a, and the distance h of the nodes
  void begin(double a, double h) {
    for (std::size_t k = 0; k < count_; ++k) rest_[k] = rows_.rest(own_[k] - 1);
    if (!fast_) return;
    first_node_ = a;
    shifted_ = false;
    levels(a);
    others();
    // The terms of a deleted row leave out a constant.
    for (std::size_t k = 0; k < count_; ++k) {
      const std::size_t i = own_[k] - 1;
      constant_[k] = rows_.value(i, c_[i] + M_[i]*a) - row(i, a, true);
      rest_[k] += constant_[k];
    }
    if (student_) return;
    first_ = level_;
    vec::map([h](vec::Real x) { return vec::exp(x*h); }, step_.data(), step_.size(), up_.data());
    for (std::size_t j = 0; j < up_.size(); ++j) down_[j] = 1./up_[j];
  }
  void side() {
    if (fast_ && !student_) level_ = first_;
    jump_ = false;
  }
  double rest(std::size_t k) const { return rest_[k]; }

  // The next node does not follow the last one.
  void jump() { jump_ = true; }

  // All integrands at the node z, the next one in direction -1 or 1, or the first one
  void next(double z, int direction, double* out) {
    const bool terms = fast_ && std::abs(z) <= reach_;
    if (terms) {
      if (student_ || jump_) {
        levels(z);
        jump_ = false;
      } else if (direction) {
        const double* ratio = direction > 0 ? up_.data() : down_.data();
        for (std::size_t j = 0; j < level_.size(); ++j) level_[j] *= ratio[j];
      }
      const double total = linear_ + across_*z - (every_ ? sum_every() : sum());
      out[0] = total;
      for (std::size_t k = 0; k < count_; ++k) {
        const double own = row(own_[k] - 1, z, !every_);
        // A difference of large terms has no digits.
        out[k + 1] = own > -1e6 && std::isfinite(total) ? total - own : without(own_[k] - 1, z);
      }
    } else {
      if (fast_ && !shifted_) {
        // the constant that the terms of all rows leave out. All further nodes on this side are out of reach, too.
        levels(first_node_);
        shift_ = plain(first_node_) - (linear_ + across_*first_node_ - sum());
        shifted_ = true;
      }
      const double total = plain(z);
      out[0] = total;
      for (std::size_t k = 0; k < count_; ++k) {
        const std::size_t i = own_[k] - 1;
        if (value_[i] > -1e6 && std::isfinite(total)) {
          out[k + 1] = total - value_[i];
        } else {
          out[k + 1] = 0.;
          for (std::size_t j = 0; j < n_; ++j) if (j != i) out[k + 1] += value_[j];
        }
      }
    }
    for (std::size_t k = 0; k <= count_; ++k) out[k] -= .5*z*z;
    if (fast_ && !terms) for (std::size_t k = 0; k <= count_; ++k) out[k] -= shift_ - (k ? constant_[k - 1] : 0.);
  }

  // A bound of the slope of the integrands in a direction at all locations from z on, without the kernel of the effect
  double rise(double z, int direction) const {
    double out = 0.;
    if (student_) {
      // The slope of log(1 + r^2) is at most one. The density only rises while the distance decreases.
      for (std::size_t j = 0; j < term_.size(); ++j) {
        const double r = start_[j] + step_[j]*z;
        if (step_[j]*direction > 0. ? r < 0. : r > 0.) out += w_[j]*std::abs(step_[j]);
      }
    } else {
      for (std::size_t i = 0; i < n_; ++i) if (M_[i] != 0.) out += std::abs(M_[i])*rows_.rise(i, c_[i] + M_[i]*z, direction*M_[i] > 0. ? 1. : -1.);
    }
    return out;
  }

private:
  // The sum of the log densities of all rows at z, without terms
  double plain(double z) {
    for (std::size_t i = 0; i < n_; ++i) eta_[i] = c_[i] + M_[i]*z;
    rows_.values(eta_.data(), value_.data());
    double sum = 0.;
    for (double v : value_) sum += v;
    return sum;
  }
  // u of every term at z
  void levels(double z) {
    for (std::size_t j = 0; j < term_.size(); ++j) level_[j] = start_[j] + step_[j]*z;
    if (student_) for (double& u : level_) u *= u;
    else vec::map([](vec::Real x) { return vec::exp(x); }, level_.data(), level_.size(), level_.data());
  }

  // g(u) of the terms of the last kind
  void others() {
    if (last_ < term_.size()) rows_.others(level_.data() + last_, own_values_.data(), term_.size() - last_, log_.data() + last_);
  }
  // The sum of w g(u) over all terms
  double sum() {
    double out = 0.;
    others();
    for (std::size_t j = 0; j < ones_; ++j) out += w_[j]*level_[j];
    for (std::size_t j = last_; j < log_.size(); ++j) out += w_[j]*log_[j];
    return out + log_product(level_.data() + ones_, others_ - ones_) + weighted_logs(level_.data() + others_, w_.data() + others_, last_ - others_);
  }
  // The same, with the logarithms of all terms
  double sum_every() {
    vec::map([](vec::Real x) { return vec::log(1. + x); }, level_.data() + ones_, last_ - ones_, log_.data() + ones_);
    others();
    double out = 0.;
    for (std::size_t j = 0; j < ones_; ++j) out += w_[j]*level_[j];
    for (std::size_t j = ones_; j < log_.size(); ++j) out += w_[j]*log_[j];
    return out;
  }

  // The part of row i that depends on z
  double row(std::size_t i, double z, bool compute) const {
    double out = slope_[i]*(c_[i] + M_[i]*z);
    for (std::size_t at = first_term_[i]; at < first_term_[i + 1]; ++at) {
      const std::size_t j = terms_of_[at];
      out -= w_[j]*(j < ones_ ? level_[j] : compute && j < last_ ? std::log1p(level_[j]) : log_[j]);
    }
    return out;
  }
  double without(std::size_t i, double z) const {
    double out = 0.;
    for (std::size_t j = 0; j < n_; ++j) if (j != i) out += row(j, z, true);
    return out;
  }

  // log prod (1 + u)
  static double log_product(const double* u, std::size_t n) {
    constexpr std::size_t kBlock = 8;
    double out = 0., part[kBlock];
    std::fill(part, part + kBlock, 1.);
    const auto finish = [&] {
      double product = 1.;
      for (double& x : part) {
        product *= x;
        if (product > 1e150 || x > 1e150) {
          out += std::log(product);
          product = 1.;
        }
        x = 1.;
      }
      out += std::log(product);
    };
    std::size_t i = 0;
    for (; i + kBlock <= n; i += kBlock) {
      double largest = 0.;
      for (std::size_t j = 0; j < kBlock; ++j) largest = std::max(largest, u[i + j]);
      if (largest > 1e15) {
        for (std::size_t j = 0; j < kBlock; ++j) out += std::log1p(u[i + j]);
      } else {
        for (std::size_t j = 0; j < kBlock; ++j) part[j] *= 1. + u[i + j];
      }
      // at most 15 digits by block
      if (i/kBlock % 8 == 7) finish();
    }
    finish();
    for (; i < n; ++i) out += std::log1p(u[i]);
    return out;
  }
  static double weighted_logs(const double* u, const double* w, std::size_t n) {
    vec::Real sum = vec::all(0.);
    std::size_t i = 0;
    for (; i + vec::kLanes <= n; i += vec::kLanes) sum += vec::load(w + i)*vec::log(1. + vec::load(u + i));
    double out = sum[0] + sum[1];
    for (; i < n; ++i) out += w[i]*std::log1p(u[i]);
    return out;
  }

  Rows& rows_;
  const int* own_;
  std::size_t count_, n_;
  std::vector<Rows::Term> term_;
  bool student_, fast_ = false, every_ = false, jump_ = false;
  // Terms represent all rows up to this distance of z from zero. Further nodes need the constant shift_ that the terms leave out.
  double reach_ = HUGE_VAL, first_node_ = 0., shift_ = 0.;
  bool shifted_ = false;
  // exponentials are the terms before 'ones_', logarithms with weight one those before 'others_', and with other weights those before 'last_'
  std::size_t ones_ = 0, others_ = 0, last_ = 0;
  const double *c_ = nullptr, *M_ = nullptr;
  double linear_ = 0., across_ = 0.;
  std::vector<double> eta_, value_, rest_, constant_, slope_, w_, p_, q_, start_, step_, level_, up_, down_, log_, first_, own_values_;
  std::vector<std::size_t> first_term_, terms_of_;
};

}  // namespace deleted
}  // namespace bt
#endif
