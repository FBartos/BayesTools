#ifndef BAYESTOOLS_GROUP_QUADRATURE_H
#define BAYESTOOLS_GROUP_QUADRATURE_H

#include "latent_rows.h"

// Log likelihood of the rows of one group with its normal effects integrated
// out. The effects move the linear predictor of the rows by F z with standard
// normal z. Center the Gauss-Hermite product rule at the last accepted iterate
// from zero. Student rows that this center does not explain start further
// searches, as do the centers that these find, and the integrand is divided between the centers that they find.
namespace bt {
namespace reduced {

// Terms of a log likelihood that depend on neither the predictor nor a shape
// See bt::reduced::row_log_likelihood().
inline double row_constant(Family family, double y, double trials) {
  switch (family) {
  case Family::kLogit:
  case Family::kProbit:
    return std::lgamma(trials + 1.) - std::lgamma(y + 1.) - std::lgamma(trials - y + 1.);
  case Family::kNegBinomial:
  case Family::kPoisson:
    return -std::lgamma(y + 1.);
  case Family::kStudent:
    return -.5*std::log(polya::kPi);
  }
  throw std::domain_error("Invalid likelihood.");
}

// The remaining terms of a row besides row_log_likelihood()
// See bt::reduced::row_log_likelihood().
inline double row_shape(Family family, double y, double sd, const Shape& shape) {
  if (family == Family::kNegBinomial) return y > 0. ? log_rising(shape.value, y) : 0.;
  if (family == Family::kStudent) {
    return log_rising(.5*shape.value, .5) - .5*shape.log - std::log(sd);
  }
  return 0.;
}

// The likelihood of a group is a product of powers, apart from a term linear
// in the predictor and the exponential term of Poisson counts. Rows with the
// same power share one logarithm.
struct Factor {
  std::size_t row;   // within the group
  double power;      // without the shape parameter
  bool failure;      // of a probit model
};

// See bt::reduced::GroupQuadrature::integrate().
inline std::vector<Factor> factors(const Rows& d, const std::vector<std::size_t>& rows) {
  std::vector<Factor> out;
  for (std::size_t i = 0; i < rows.size(); ++i) {
    const double y = d.y[rows[i]], trials = d.trials[rows[i]];
    if (d.family == Family::kProbit) {
      if (y > 0.) out.push_back({i, y, false});
      if (trials > y) out.push_back({i, trials - y, true});
    } else {
      out.push_back({i, d.family == Family::kLogit ? trials : d.family == Family::kNegBinomial ? y : 0., false});
    }
  }
  std::sort(out.begin(), out.end(), [](const Factor& a, const Factor& b) { return a.power < b.power; });
  return out;
}

class GroupQuadrature {
  std::size_t n_ = 0, r_ = 0;
  double largest_ = 0.;  // squared length of a row of F
  std::vector<double> F_, eta_, z_, H_, g_, step_, trial_, C_, G_, E_, level_, bound_, product_, sum_;

  // One normal approximation to a part of the integrand of Student rows
  struct Center { std::vector<double> z, H, C; double log_mass; };

  // Squared length of z - center in units of its approximation
  static double distance(const Center& center, const std::vector<double>& z) {
    const std::size_t r = z.size();
    double sum = 0.;
    for (std::size_t j = 0; j < r; ++j) {
      double s = 0.;
      for (std::size_t i = j; i < r; ++i) s += center.H[i + r*j]*(z[i] - center.z[i]);
      sum += s*s;
    }
    return sum;
  }

  // Whether the predictors of all rows at a and b differ by at most 'near'
  // See bt::reduced::GroupQuadrature::centers().
  bool close(const std::vector<double>& a, const std::vector<double>& b, double near) const {
    double length = 0.;
    for (std::size_t j = 0; j < r_; ++j) length += (a[j] - b[j])*(a[j] - b[j]);
    if (length*largest_ <= near*near) return true;
    for (std::size_t i = 0; i < n_; ++i) {
      double x = 0.;
      for (std::size_t j = 0; j < r_; ++j) x += F_[i + n_*j]*(a[j] - b[j]);
      if (std::abs(x) > near) return false;
    }
    return true;
  }

  // F becomes lower triangular with r columns and the same F F'. The number of
  // dimensions is then at most the number of rows.
  // See bt::reduced::GroupQuadrature::integrate().
  void compress(std::size_t q) {
    std::vector<double> L(n_*std::min(n_, q), 0.), Q;
    double largest = 0.;
    for (std::size_t i = 0; i < n_; ++i) {
      double s = 0.;
      for (std::size_t j = 0; j < q; ++j) s += F_[i + n_*j]*F_[i + n_*j];
      largest = std::max(largest, s);
    }
    largest_ = largest;
    std::vector<double> row(q);
    r_ = 0;
    for (std::size_t i = 0; i < n_; ++i) {
      for (std::size_t j = 0; j < q; ++j) row[j] = F_[i + n_*j];
      for (int pass = 0; pass < 2; ++pass) for (std::size_t a = 0; a < r_; ++a) {
        double s = 0.;
        for (std::size_t j = 0; j < q; ++j) s += row[j]*Q[a*q + j];
        L[i + n_*a] += s;
        for (std::size_t j = 0; j < q; ++j) row[j] -= s*Q[a*q + j];
      }
      double s = 0.;
      for (double x : row) s += x*x;
      if (s <= 1e-20*largest || r_ == std::min(n_, q)) continue;
      s = std::sqrt(s);
      L[i + n_*r_] = s;
      for (double x : row) Q.push_back(x/s);
      ++r_;
    }
    F_.swap(L);
  }

  // See bt::reduced::GroupQuadrature::integrate().
  double height(const Rows& d, const std::size_t* rows, const std::vector<double>& z, double sd, const Shape& shape) {
    double sum = 0.;
    for (double x : z) sum -= .5*x*x;
    for (std::size_t i = 0; i < n_; ++i) {
      double x = eta_[i];
      for (std::size_t j = 0; j < r_; ++j) x += F_[i + n_*j]*z[j];
      sum += row_log_likelihood(d.family, d.y[rows[i]], d.trials[rows[i]], x, sd, shape);
    }
    return sum;
  }

  // Cholesky factor of H in its lower triangle
  // See bt::reduced::GroupQuadrature::integrate().
  void factor() {
    for (std::size_t j = 0; j < r_; ++j) {
      for (std::size_t i = j; i < r_; ++i) {
        double s = H_[i + r_*j];
        for (std::size_t k = 0; k < j; ++k) s -= H_[i + r_*k]*H_[j + r_*k];
        H_[i + r_*j] = i == j ? std::sqrt(s) : s/H_[j + r_*j];
      }
    }
  }

  // Gradient and working information at z. Student rows use the conditional
  // mean precision of the normal mixture.
  // See bt::reduced::GroupQuadrature::integrate().
  void slopes(const Rows& d, const std::size_t* rows, double sd, const Shape& shape) {
    g_.assign(r_, 0.);
    H_.assign(r_*r_, 0.);
    for (std::size_t j = 0; j < r_; ++j) { g_[j] = -z_[j]; H_[j + r_*j] = 1.; }
    for (std::size_t i = 0; i < n_; ++i) {
      double x = eta_[i];
      for (std::size_t j = 0; j < r_; ++j) x += F_[i + n_*j]*z_[j];
      std::pair<double, double> s;
      if (d.family == Family::kStudent) {
        const double e = d.y[rows[i]] - x, w = (shape.value + 1.)/(shape.value*sd*sd + e*e);
        s = {w*e, w};
      } else {
        s = row_slopes(d.family, d.y[rows[i]], d.trials[rows[i]], x, shape);
      }
      for (std::size_t j = 0; j < r_; ++j) {
        const double f = F_[i + n_*j];
        g_[j] += f*s.first;
        for (std::size_t k = j; k < r_; ++k) H_[k + r_*j] += f*s.second*F_[i + n_*k];
      }
    }
    factor();
  }

  // Returns false once the search from 'start' comes close to a known center,
  // with all predictors within 'near' of it.
  // See bt::reduced::GroupQuadrature::integrate().
  bool find_mode(const Rows& d, const std::size_t* rows, double sd, const Shape& shape, std::vector<double> start,
                 const std::vector<Center>& known = {}, double near = 0.) {
    z_ = std::move(start);
    double now = height(d, rows, z_, sd, shape);
    for (int iteration = 0; iteration < 100; ++iteration) {
      for (const Center& center : known) if (distance(center, z_) < .1 || close(z_, center.z, near)) return false;
      slopes(d, rows, sd, shape);
      step_ = g_;
      for (std::size_t j = 0; j < r_; ++j) {
        for (std::size_t k = 0; k < j; ++k) step_[j] -= H_[j + r_*k]*step_[k];
        step_[j] /= H_[j + r_*j];
      }
      for (std::size_t j = r_; j-- > 0;) {
        for (std::size_t k = j + 1; k < r_; ++k) step_[j] -= H_[k + r_*j]*step_[k];
        step_[j] /= H_[j + r_*j];
      }
      double size = 0., scale = 1., next = now;
      for (double x : step_) size = std::max(size, std::abs(x));
      if (size < 1e-5) return true;
      for (int half = 0; half < 40; ++half, scale *= .5) {
        trial_ = z_;
        for (std::size_t j = 0; j < r_; ++j) trial_[j] += scale*step_[j];
        next = height(d, rows, trial_, sd, shape);
        if (next >= now) break;
      }
      if (!(next >= now)) return true;
      z_ = trial_;
      now = next;
    }
    slopes(d, rows, sd, shape);
    return true;
  }

  // Columns of the inverse transposed factor scale the nodes. Returns the log
  // determinant of the scale.
  // See bt::reduced::GroupQuadrature::integrate().
  double scale_nodes() {
    double jacobian = 0.;
    C_.assign(r_*r_, 0.);
    for (std::size_t c = 0; c < r_; ++c) {
      C_[c + r_*c] = 1./H_[c + r_*c];
      jacobian -= std::log(H_[c + r_*c]);
      for (std::size_t j = c; j-- > 0;) {
        double s = 0.;
        for (std::size_t k = j + 1; k <= c; ++k) s += H_[k + r_*j]*C_[k + r_*c];
        C_[j + r_*c] = -s/H_[j + r_*j];
      }
    }
    return jacobian;
  }

  // Centers of the integrand of Student rows. From each center, a search starts
  // at the closest points where the predictor of one row equals its response.
  // Starts within half of sd sqrt(shape) of an earlier one in the predictors of
  // all rows are left out.
  // See bt::reduced::GroupQuadrature::integrate().
  std::vector<Center> centers(const Rows& d, const std::size_t* rows, double sd, const Shape& shape) {
    std::vector<Center> out;
    double top = -std::numeric_limits<double>::infinity();
    const auto add = [&]() {
      const double jacobian = scale_nodes();
      out.push_back({z_, H_, C_, jacobian + height(d, rows, z_, sd, shape)});
      top = std::max(top, out.back().log_mass);
    };
    const double near = .5*sd*std::sqrt(shape.value);
    std::vector<std::vector<double>> tried;
    add();
    for (std::size_t c = 0; c < out.size(); ++c) {
      // Combinations with a center of a negligible share are negligible too.
      if (c && out[c].log_mass < top - 20.) continue;
      const std::vector<double> from = out[c].z, C = out[c].C;
      tried.push_back(from);
      std::vector<double> toward(r_), part(r_), z;
      // Two metrics give the closest point: that of the prior, and that of the
      // approximation, which leaves rows explained in other directions in place.
      for (int metric = 0; metric < (r_ > 1 ? 2 : 1); ++metric) for (std::size_t i = 0; i < n_; ++i) {
        double length = 0., e = d.y[rows[i]] - eta_[i];
        for (std::size_t j = 0; j < r_; ++j) { toward[j] = F_[i + n_*j]; e -= toward[j]*from[j]; }
        if (metric) {
          for (std::size_t k = 0; k < r_; ++k) {
            part[k] = 0.;
            for (std::size_t j = 0; j <= k; ++j) part[k] += C[j + r_*k]*toward[j];
          }
          for (std::size_t j = 0; j < r_; ++j) {
            toward[j] = 0.;
            for (std::size_t k = j; k < r_; ++k) toward[j] += C[j + r_*k]*part[k];
          }
        }
        for (std::size_t j = 0; j < r_; ++j) length += F_[i + n_*j]*toward[j];
        if (!(length > 0.)) continue;
        z = from;
        for (std::size_t j = 0; j < r_; ++j) z[j] += toward[j]*e/length;
        bool known = false;
        for (const std::vector<double>& own : tried) if (close(z, own, near)) { known = true; break; }
        if (known) continue;
        tried.push_back(z);
        if (find_mode(d, rows, sd, shape, z, out, near)) add();
      }
    }
    out.erase(std::remove_if(out.begin(), out.end(), [&](const Center& own) { return own.log_mass < top - 16.; }), out.end());
    return out;
  }

  // Log integral of Student rows with several centers, relative to the constants
  // See bt::reduced::GroupQuadrature::integrate().
  double divide(const Rows& d, const std::size_t* rows, double sd, const Shape& shape, const std::vector<Center>& center,
                const std::vector<double>& node, const std::vector<double>& log_weight) {
    double top = -std::numeric_limits<double>::infinity(), sum = 0.;
    const auto add = [](double value, double& top, double& sum) {
      if (value > top) { sum = sum*std::exp(top - value) + 1.; top = value; } else sum += std::exp(value - top);
    };
    std::vector<double> z(r_), height_of(center.size());
    for (std::size_t k = 0; k < center.size(); ++k) {
      height_of[k] = center[k].log_mass;
      for (std::size_t j = 0; j < r_; ++j) height_of[k] += std::log(center[k].H[j + r_*j]);
    }
    for (const Center& own : center) {
      std::vector<std::size_t> at(r_, 0);
      for (;;) {
        z = own.z;
        double weight = own.log_mass;
        for (std::size_t c = 0; c < r_; ++c) {
          weight += log_weight[at[c]];
          for (std::size_t j = 0; j <= c; ++j) z[j] += own.C[j + r_*c]*node[at[c]];
        }
        // Density of the mixture of approximations, without (2 pi)^(-r/2)
        double most = -std::numeric_limits<double>::infinity(), total = 0.;
        for (std::size_t k = 0; k < center.size(); ++k) add(height_of[k] - .5*distance(center[k], z), most, total);
        add(weight + height(d, rows, z, sd, shape) - most - std::log(total), top, sum);
        std::size_t c = 0;
        while (c < r_ && ++at[c] == node.size()) at[c++] = 0;
        if (c == r_) break;
      }
    }
    return top + std::log(sum);
  }

  // Log of the sum over the rule of the integrand, relative to the constants.
  // The exponential of the predictor is a product over the axes of the rule,
  // so that no node needs one. NaN for a predictor that is too large, and for
  // a large shape parameter, whose factors are too close to one.
  // See bt::reduced::GroupQuadrature::integrate().
  double sum_rule(const Rows& d, const std::size_t* rows, const std::vector<Factor>& factor, double sd, const Shape& shape,
                  const std::vector<double>& node, const std::vector<double>& log_weight) {
    const std::size_t m = node.size(), n = n_, r = r_;
    const bool normal = d.family == Family::kProbit || d.family == Family::kStudent;
    if (shape.value > 1e6) return std::numeric_limits<double>::quiet_NaN();
    const double shift = d.family == Family::kNegBinomial ? shape.log : 0., far = node[0] > 0. ? node[0] : -node[0];
    // The predictor at the nodes is level[r] + G t.
    G_.assign(n*r, 0.);
    level_.assign(n*(r + 1), 0.);
    bound_.assign(n, 0.);
    std::vector<double> slope(r, 0.);
    double linear = 0.;
    for (std::size_t i = 0; i < n; ++i) {
      double x = eta_[i] - shift, reach = 0.;
      for (std::size_t j = 0; j < r; ++j) x += F_[i + n*j]*z_[j];
      for (std::size_t c = 0; c < r; ++c) {
        double s = 0.;
        for (std::size_t j = 0; j <= c; ++j) s += F_[i + n*j]*C_[j + r*c];
        if (d.family == Family::kStudent) s /= sd;
        if (!normal) slope[c] += d.y[rows[i]]*s;
        G_[i + n*c] = s;
        reach += std::abs(s)*far;
      }
      if (!normal) linear += d.y[rows[i]]*x;
      if (d.family == Family::kStudent) x = (x - d.y[rows[i]])/sd;
      reach += std::abs(x);
      bound_[i] = d.family == Family::kStudent ? std::log1p(reach*reach/shape.value) : d.family == Family::kProbit ? -log_cdf(-reach) : reach + 1.;
      if (!(bound_[i] < 600.)) return std::numeric_limits<double>::quiet_NaN();
      level_[i + n*r] = normal ? x : std::exp(x);
    }
    E_.resize(n*m*r);
    for (std::size_t c = 0; c < r; ++c) for (std::size_t i = 0; i < n; ++i) for (std::size_t k = 0; k < m; ++k) {
      const double s = G_[i + n*c]*node[k];
      E_[k + m*(i + n*c)] = normal ? s : std::exp(s);
    }
    const double *y = E_.data(), *x = level_.data() + n;
    product_.resize(m);
    sum_.resize(m);
    std::vector<std::size_t> at(r, 0);
    double top = -std::numeric_limits<double>::infinity(), total = 0.;
    for (std::size_t changed = r - 1;;) {
      for (std::size_t c = changed; c >= 1; --c) {
        const double *above = level_.data() + n*(c + 1), *e = E_.data() + n*m*c + at[c];
        double* own = level_.data() + n*c;
        for (std::size_t i = 0; i < n; ++i) own[i] = normal ? above[i] + e[m*i] : above[i]*e[m*i];
      }
      // Axis 0 moves only the first innovation.
      double outer = linear, first = z_[0];
      for (std::size_t j = 0; j < r; ++j) {
        double z = z_[j];
        for (std::size_t c = std::max<std::size_t>(j, 1); c < r; ++c) z += C_[j + r*c]*node[at[c]];
        if (j) outer -= .5*z*z; else first = z;
      }
      for (std::size_t c = 1; c < r; ++c) outer += log_weight[at[c]] + .5*node[at[c]]*node[at[c]] + slope[c]*node[at[c]];
      std::fill(sum_.begin(), sum_.end(), 0.);
      std::fill(product_.begin(), product_.end(), 1.);
      if (d.family == Family::kPoisson) {
        for (std::size_t i = 0; i < n; ++i) for (std::size_t k = 0; k < m; ++k) sum_[k] -= x[i]*y[k + m*i];
      } else {
        double used = 0.;
        for (std::size_t f = 0; f < factor.size(); ++f) {
          const std::size_t i = factor[f].row;
          const double *e = y + m*i, own = x[i];
          if (d.family == Family::kProbit) {
            const double sign = (factor[f].failure ? 1. : -1.)/std::sqrt(2.);
            for (std::size_t k = 0; k < m; ++k) product_[k] *= .5*std::erfc(sign*(own + e[k]));
          } else if (d.family == Family::kStudent) {
            const double a = 1./shape.value;
            for (std::size_t k = 0; k < m; ++k) product_[k] *= 1. + a*(own + e[k])*(own + e[k]);
          } else {
            for (std::size_t k = 0; k < m; ++k) product_[k] *= 1. + own*e[k];
          }
          used += bound_[i];
          const bool last = f + 1 == factor.size();
          if (last || factor[f + 1].power != factor[f].power || used + bound_[factor[f + 1].row] > 600.) {
            const double power = d.family == Family::kProbit ? factor[f].power : d.family == Family::kLogit ? -factor[f].power :
                                 d.family == Family::kNegBinomial ? -(factor[f].power + shape.value) : -.5*(shape.value + 1.);
            for (std::size_t k = 0; k < m; ++k) { sum_[k] += power*std::log(product_[k]); product_[k] = 1.; }
            used = 0.;
          }
        }
      }
      for (std::size_t k = 0; k < m; ++k) {
        const double t = node[k], z = first + C_[0]*t;
        const double value = outer + sum_[k] + log_weight[k] + .5*t*t + slope[0]*t - .5*z*z;
        if (value > top) { total = total*std::exp(top - value) + 1.; top = value; } else total += std::exp(value - top);
      }
      std::size_t c = 1;
      while (c < r && ++at[c] == m) at[c++] = 0;
      if (c >= r) break;
      changed = c;
    }
    return top + std::log(total);
  }

public:
  // F: rows by q loadings of the group's effects, eta: the predictor without them
  // See bt::reduced::GroupQuadrature::integrate().
  void load(std::vector<double> F, std::vector<double> eta, std::size_t q) {
    F_ = std::move(F);
    eta_ = std::move(eta);
    n_ = eta_.size();
    compress(q);
  }
  std::size_t dimensions() const { return r_; }

  // Nodes and log weights of the rule for the standard normal law
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Integrated likelihood of one group
  //'
  //' Each draw supplies one score for leave-one-group-out analysis.
  //'
  //' @section Model and estimand of the group log likelihood:
  //' At fixed shape and scale, `bt_group_loglik()` copies `linear` into `eta_`,
  //' including offsets and effects held fixed. Concatenate the supplied
  //' products \eqn{Z_b L_b} into \eqn{F} in predictor units. Multiply
  //' relative Student loadings by the residual scale before calling.
  //' For normalized row laws \eqn{f_i}, integrate one shared standard
  //' normal vector \eqn{z} over all rows of the group.
  //' \deqn{L=\log\int\varphi_q(z)\prod_{i\in g} f_i(y_i\mid\eta_i+F_i z)\,dz.}
  //'
  //' @section Derivation:
  //' 1. `compress` orthogonalizes the rows of `F_` twice. If \eqn{F=BQ}
  //'    with orthonormal rows of \eqn{Q}, then \eqn{Qz\sim N(0,I_r)} and
  //'    \eqn{BB^\top=FF^\top}. Keep \eqn{B} as the new `F_`. Squared
  //'    residuals at most \eqn{10^{-20}} times the largest squared row
  //'    norm are treated as zero. Rank zero needs just the conditional score.
  //' 2. Sum `row_constant` and `row_shape` into \eqn{D}. With the remaining
  //'    kernels \eqn{\ell_i} from `row_log_likelihood()`, `height()` and `slopes()` compute
  //'    \deqn{h(z)=-z^\top z/2+\sum_i\ell_i(\eta_i+F_i z),\quad g=F^\top\ell'-z,\quad H=I+F^\top\mathrm{diag}(w)F.}
  //'    `bt::reduced::row_slopes()` supplies \eqn{w=-\ell''} for discrete
  //'    rows. For Student errors with residual \eqn{e}, scale \eqn{s} and
  //'    degrees of freedom \eqn{a}, the score is \eqn{we} where
  //'    \eqn{w=(a+1)/(as^2+e^2)}. Use this positive conditional mean
  //'    precision in place of observed curvature, which can be negative.
  //' 3. Starting at zero, `find_mode` solves \eqn{H\Delta=g}, halving
  //'    steps until height does not fall. The last center is \eqn{b}.
  //'    For Student data \eqn{h} can have several modes. \eqn{\ell_i} is
  //'    concave only for \eqn{|e_i|<s\sqrt{a}}. `centers` starts another
  //'    search from every center \eqn{b_k} found and every row, at the point
  //'    closest to \eqn{b_k} that gives the row a zero residual \eqn{e_i}:
  //'    \deqn{b_k+\frac{Mf_ie_i}{f_i^\top Mf_i},\qquad M\in\{I,H_k^{-1}\}}
  //'    with \eqn{f_i} the loadings of the row. The metric \eqn{H_k} keeps rows
  //'    that \eqn{b_k} explains in other directions in place, so that the
  //'    searches reach combinations of the solutions of different effects,
  //'    also of correlated predictors. It leaves out a
  //'    start whose predictors are all within \eqn{s\sqrt{a}/2} of an earlier
  //'    start or its center, ends a search that comes as close to a known
  //'    center, does not continue from a center with
  //'    \eqn{m_k} of step 5 below \eqn{e^{-20}} of the largest, and drops
  //'    those below \eqn{e^{-16}}. A center is a stationary point, which can
  //'    be a saddle point between two maxima.
  //'    `factor` stores the lower factor
  //'    \eqn{H=AA^\top}. Set `C_` \eqn{=A^{-\top}} by back substitution.
  //' 4. Substitute \eqn{z=b+Ct}. The Jacobian is
  //'    \eqn{|\det C|=\prod_j A_{jj}^{-1}}. Dividing by the standard
  //'    normal density of \eqn{t} cancels \eqn{(2\pi)^{-r/2}}. With
  //'    tensor nodes \eqn{t} and products of normal weights \eqn{W_t},
  //'    \deqn{L_m=D-\sum_j\log A_{jj}+\log\sum_t W_t\exp[h(b+Ct)+t^\top t/2].}
  //'    `sum_rule` uses `G_` \eqn{=FC} (divided by scale for Student),
  //'    factors exponentials across axes and multiplies terms with equal
  //'    powers before taking logs. `top` scales the sum. The fallback
  //'    evaluates the same expression directly with `height`.
  //' 5. With several centers \eqn{b_k}, let \eqn{q_k} be the normal density
  //'    with mean \eqn{b_k} and covariance \eqn{C_kC_k^\top}, and
  //'    \eqn{m_k=|\det C_k|\exp[h(b_k)]}. For every \eqn{z}
  //'    \deqn{e^{h(z)}=\sum_k m_kq_k(z)\,\frac{e^{h(z)}}{\sum_j m_jq_j(z)}.}
  //'    `divide` integrates each part with the rule of its own \eqn{q_k}.
  //'    One center gives step 4. The identity holds for any choice of
  //'    centers, but the error of the finite rules depends on them.
  //' 6. The rule integrates polynomials through degree \eqn{2m-1} per
  //'    axis under standard normal weight. The remaining integrand is
  //'    generally nonpolynomial. For ranks one to four `bt_group_loglik()`
  //'    uses \eqn{m=15,11,7,5}, respectively. It reports the maximum
  //'    \eqn{|L_{2m+1}-L_m|} over groups and the union of up to 25 evenly
  //'    spaced draws and up to 25 with largest loading score
  //'    \eqn{\sum_{b,j}\mathrm{mean}_i(Z_{bij}^2)\sum_k L_{bjk}^2}
  //'    for term factors \eqn{L_b}. The sets can overlap. Higher ranks are refused.
  //'
  //' @section What must not change:
  //' Keep the joint product inside the integral. The refinement measures
  //' change only. Both rules use the same centers and can miss mass at a mode
  //' that no search finds.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-group-loglik.R`
  //' * `tests/testthat/test-maths-likelihood-kernels.R`
  //' * `maths/checks/row-identities.wl`
  //'
  //' @param d,rows Row data and indices of this group.
  //' @param factor Equal-power grouping of the likelihood factors.
  //' @param sd,shape Student scale and applicable shape.
  //' @param node,log_weight Standard normal nodes and log weights on one axis.
  //' @return Approximate normalized log likelihood for one group and draw.
  //' @noRd
  double integrate(const Rows& d, const std::size_t* rows, const std::vector<Factor>& factor, double sd, const Shape& shape,
                   const std::vector<double>& node, const std::vector<double>& log_weight) {
    double constant = 0.;
    for (std::size_t i = 0; i < n_; ++i) {
      constant += row_constant(d.family, d.y[rows[i]], d.trials[rows[i]]) + row_shape(d.family, d.y[rows[i]], sd, shape);
    }
    find_mode(d, rows, sd, shape, std::vector<double>(r_, 0.));
    if (!r_) return constant + height(d, rows, z_, sd, shape);
    if (d.family == Family::kStudent) {
      const std::vector<Center> center = centers(d, rows, sd, shape);
      if (center.size() > 1) return constant + divide(d, rows, sd, shape, center, node, log_weight);
      z_ = center[0].z;
      H_ = center[0].H;
    }
    constant += scale_nodes();
    const double fast = sum_rule(d, rows, factor, sd, shape, node, log_weight);
    if (!std::isnan(fast)) return constant + fast;
    std::vector<std::size_t> at(r_, 0);
    std::vector<double> z(r_);
    double top = -std::numeric_limits<double>::infinity(), sum = 0.;
    for (;;) {
      z = z_;
      double weight = 0.;
      for (std::size_t c = 0; c < r_; ++c) {
        const double t = node[at[c]];
        weight += log_weight[at[c]] + .5*t*t;
        for (std::size_t j = 0; j <= c; ++j) z[j] += C_[j + r_*c]*t;
      }
      const double value = weight + height(d, rows, z, sd, shape);
      if (value > top) { sum = sum*std::exp(top - value) + 1.; top = value; } else sum += std::exp(value - top);
      std::size_t c = 0;
      while (c < r_ && ++at[c] == node.size()) at[c++] = 0;
      if (c == r_) break;
    }
    return constant + top + std::log(sum);
  }
};

} // namespace reduced
} // namespace bt

#endif
