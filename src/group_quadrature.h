#ifndef BAYESTOOLS_GROUP_QUADRATURE_H
#define BAYESTOOLS_GROUP_QUADRATURE_H

#include "latent_rows.h"

// Log likelihood of the rows of one group with its normal effects integrated
// out. The effects move the linear predictor of the rows by F z with standard
// normal z. The rule is a product of Gauss-Hermite rules, centered at the mode
// of the integrand and scaled by its curvature there (Pinheiro and Bates 1995).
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
  std::vector<double> F_, eta_, z_, H_, g_, step_, trial_, C_, G_, E_, level_, bound_, product_, sum_;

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

  // Gradient and curvature at z. The curvature of a t law is that of the
  // normal law with its expected precision, which is positive everywhere.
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

  // See bt::reduced::GroupQuadrature::integrate().
  void find_mode(const Rows& d, const std::size_t* rows, double sd, const Shape& shape) {
    z_.assign(r_, 0.);
    double now = height(d, rows, z_, sd, shape);
    for (int iteration = 0; iteration < 100; ++iteration) {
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
      if (size < 1e-5) return;
      for (int half = 0; half < 40; ++half, scale *= .5) {
        trial_ = z_;
        for (std::size_t j = 0; j < r_; ++j) trial_[j] += scale*step_[j];
        next = height(d, rows, trial_, sd, shape);
        if (next >= now) break;
      }
      if (!(next >= now)) return;
      z_ = trial_;
      now = next;
    }
    slopes(d, rows, sd, shape);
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
  // MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
  // BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
  // same quantities.
  //' Integrated likelihood of one group
  //'
  //' `bt_group_loglik()` uses this score for leave-one-group-out prediction.
  //'
  //' @section Model and estimand of the group log likelihood:
  //' At one draw, condition on base predictors `eta_` (including offsets),
  //' shape, scale and supplied group loadings. Let \eqn{F} concatenate the
  //' products of each group design with its covariance factor. Integrate
  //' one shared standard normal vector \eqn{z} over the joint law of all
  //' rows of this group. For the normalized densities or masses of
  //' `bt::reduced::row_log_likelihood()`, the target is
  //' \deqn{L=\log\int\varphi_q(z)\prod_{i\in g} f_i(y_i\mid\eta_i+F_i z)\,dz.}
  //'
  //' @section Derivation:
  //' 1. `compress` orthogonalizes the rows of `F_` twice. If \eqn{F=BQ}
  //'    with orthonormal rows of \eqn{Q}, then \eqn{Qz\sim N(0,I_r)} and
  //'    \eqn{BB^\top=FF^\top}. Keep \eqn{B} as the new `F_`. Squared
  //'    residuals at most \eqn{10^{-20}} times the largest squared row
  //'    norm are treated as zero. Rank zero needs just the conditional score.
  //' 2. Sum `row_constant` and `row_shape` into \eqn{D}. With the remaining
  //'    predictor kernels \eqn{\ell_i}, `height` and `slopes` compute
  //'    \deqn{h(z)=-z^\top z/2+\sum_i\ell_i(\eta_i+F_i z),\quad g=F^\top\ell'-z,\quad H=I+F^\top\mathrm{diag}(w)F.}
  //'    `bt::reduced::row_slopes()` supplies \eqn{w=-\ell''} for discrete
  //'    rows. For Student errors with residual \eqn{e}, scale \eqn{s} and
  //'    degrees of freedom \eqn{a}, the score is \eqn{we} where
  //'    \eqn{w=(a+1)/(as^2+e^2)}. Use this positive conditional mean
  //'    precision in place of observed curvature, which can be negative.
  //' 3. Starting at zero, `find_mode` solves \eqn{H\Delta=g}, halving
  //'    steps until height does not fall. The last center \eqn{b} need
  //'    not be a mode for Student data. `factor` stores the lower factor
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
  //' 5. The rule integrates polynomials through degree \eqn{2m-1} per
  //'    axis under standard normal weight. The remaining integrand is
  //'    generally nonpolynomial. For ranks one to four `bt_group_loglik()`
  //'    uses \eqn{m=15,11,7,5}, respectively. It reports the maximum
  //'    \eqn{|L_{2m+1}-L_m|} over groups and the union of up to 25 evenly
  //'    spaced draws and 25 with largest loading score
  //'    \eqn{\sum_{b,j}\mathrm{mean}_i(Z_{bij}^2)\sum_k L_{bjk}^2}
  //'    for term factors \eqn{L_b}. Higher ranks are refused.
  //'
  //' @section What must not change:
  //' Keep the joint product inside the integral. The refinement measures
  //' change only. Both rules can miss mass, especially at separated modes.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-group-loglik.R`
  //' * `tests/testthat/test-maths-t6.R`
  //' * `maths/checks/row-identities.wl`
  //'
  //' @param d,rows Row data and indices of this group.
  //' @param factor Equal-power grouping of the likelihood factors.
  //' @param sd,shape Student scale and applicable shape.
  //' @param node,log_weight Standard normal nodes and log weights on one axis.
  //' @return Approximate normalized log likelihood for one group and draw.
  //' @name bt::reduced::GroupQuadrature::integrate
  //' @noRd
  double integrate(const Rows& d, const std::size_t* rows, const std::vector<Factor>& factor, double sd, const Shape& shape,
                   const std::vector<double>& node, const std::vector<double>& log_weight) {
    double constant = 0.;
    for (std::size_t i = 0; i < n_; ++i) {
      constant += row_constant(d.family, d.y[rows[i]], d.trials[rows[i]]) + row_shape(d.family, d.y[rows[i]], sd, shape);
    }
    find_mode(d, rows, sd, shape);
    if (!r_) return constant + height(d, rows, z_, sd, shape);
    // Columns of the inverse transposed factor scale the nodes
    C_.assign(r_*r_, 0.);
    for (std::size_t c = 0; c < r_; ++c) {
      C_[c + r_*c] = 1./H_[c + r_*c];
      constant -= std::log(H_[c + r_*c]);
      for (std::size_t j = c; j-- > 0;) {
        double s = 0.;
        for (std::size_t k = j + 1; k <= c; ++k) s += H_[k + r_*j]*C_[k + r_*c];
        C_[j + r_*c] = -s/H_[j + r_*j];
      }
    }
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
