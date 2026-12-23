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
inline double row_shape(Family family, double y, double sd, const Shape& shape) {
  if (family == Family::kNegBinomial) return y > 0. ? std::lgamma(y + shape.value) - std::lgamma(shape.value) : 0.;
  if (family == Family::kStudent) {
    return std::lgamma(.5*(shape.value + 1.)) - std::lgamma(.5*shape.value) - .5*shape.log - std::log(sd);
  }
  return 0.;
}

class GroupQuadrature {
  std::size_t n_ = 0, r_ = 0;
  std::vector<double> F_, eta_, z_, H_, g_, step_, trial_, C_, at_;

  // F becomes lower triangular with r columns and the same F F'. The number of
  // dimensions is then at most the number of rows.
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

public:
  // F: rows by q loadings of the group's effects, eta: the predictor without them
  void load(std::vector<double> F, std::vector<double> eta, std::size_t q) {
    F_ = std::move(F);
    eta_ = std::move(eta);
    n_ = eta_.size();
    compress(q);
  }
  std::size_t dimensions() const { return r_; }

  // Nodes and log weights of the rule for the standard normal law
  double integrate(const Rows& d, const std::size_t* rows, double sd, const Shape& shape, const std::vector<double>& node,
                   const std::vector<double>& log_weight) {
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
