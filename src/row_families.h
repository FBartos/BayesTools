#ifndef BAYESTOOLS_ROW_FAMILIES_H
#define BAYESTOOLS_ROW_FAMILIES_H

#include "gaussian_reduced.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

// Likelihoods whose parameters all have a linear predictor. A family is the
// normalized log density of one row given the predictors of its parameters.
// The first parameter is the mean on the scale of its link, and all others
// have the link of the data: log(theta) or log(theta - 1).
namespace bt {
namespace rows {

enum class Law { kGaussian = 1, kStudent, kNegBinomial };
enum class Link { kNone = 0, kLog, kLogMinusOne };

constexpr double kLogTwoPi = 1.837877066409345483560659472811235279;
constexpr double kLogPi = 1.144729885849400174143427351353058712;

// log Gamma(a + b) - log Gamma(a) without the rounding error of two large terms
inline double log_rising(double a, double b) {
  if (a < 1000.) return std::lgamma(a + b) - std::lgamma(a);
  return (a + b - .5)*std::log1p(b/a) + b*(std::log(a) - 1.) + (1./(a + b) - 1./a)/12.;
}

// The data of one JAGS constant: law, rows, parameters, their links and
// sources, and for each row its response, its size (a weight or number of
// trials) and the part of its log density that no parameter changes. The
// source of a parameter is the number of its linear predictor, or -s for the
// s-th scalar.
struct Data {
  static constexpr std::size_t kHeader = 3;
  Law law;
  std::size_t n, m;
  const double *link, *source, *y, *size, *constant;

  static std::size_t length(std::size_t n, std::size_t m) { return kHeader + 2*m + 3*n; }

  Data(const double* v, std::size_t available) {
    if (available < kHeader) throw std::domain_error("Invalid data of a likelihood.");
    const std::size_t code = reduced::Plan::at(v, 0);
    n = reduced::Plan::at(v, 1);
    m = reduced::Plan::at(v, 2);
    if (code < 1 || code > 3 || !m || length(n, m) != available) throw std::domain_error("Invalid data of a likelihood.");
    law = static_cast<Law>(code);
    link = v + kHeader;
    source = link + m;
    y = source + m;
    size = y + n;
    constant = size + n;
  }

  Link link_of(std::size_t j) const { return static_cast<Link>(static_cast<int>(link[j])); }

  // The predictors of all parameters by rows, from the stacked linear
  // predictors and the scalars
  void gather(const double* eta, std::size_t length, const double* scalar, std::size_t scalars, std::vector<double>& out) const {
    out.resize(n*m);
    for (std::size_t j = 0; j < m; ++j) {
      const bool own = source[j] > 0.;
      const std::size_t s = static_cast<std::size_t>(std::abs(source[j])) - 1;
      if (own ? (s + 1)*n > length : s >= scalars) throw std::domain_error("A parameter of the likelihood is missing.");
      for (std::size_t i = 0; i < n; ++i) out[i*m + j] = own ? eta[s*n + i] : scalar[s];
    }
  }
};

inline std::size_t parameters(Law law) {
  switch (law) {
  case Law::kGaussian: case Law::kNegBinomial: return 2;
  case Law::kStudent: return 3;
  }
  throw std::domain_error("Invalid likelihood.");
}

// The part of the log density of a row that depends on the data only
inline double constant(Law law, double y, double size) {
  switch (law) {
  case Law::kGaussian: return .5*(std::log(size) - kLogTwoPi);
  case Law::kStudent: return -.5*kLogPi;
  case Law::kNegBinomial: return -std::lgamma(y + 1.);
  }
  throw std::domain_error("Invalid likelihood.");
}

// A positive parameter and its logarithm
struct Positive {
  double value, log;
  Positive(double eta, Link link) : value(std::exp(eta)), log(eta) {
    if (link == Link::kLogMinusOne) {
      log = std::log1p(value);
      value += 1.;
    }
  }
};

// Log density of row i without its constant given the predictors of the row
inline double log_density(const Data& d, std::size_t i, const double* x) {
  const double y = d.y[i];
  switch (d.law) {
  case Law::kGaussian: {
    const Positive sd(x[1], d.link_of(1));
    const double z = (y - x[0])/sd.value;
    return -sd.log - .5*d.size[i]*z*z;
  }
  case Law::kStudent: {
    const Positive sd(x[1], d.link_of(1)), nu(x[2], d.link_of(2));
    const double z = (y - x[0])/sd.value;
    return log_rising(.5*nu.value, .5) - .5*nu.log - sd.log - .5*(nu.value + 1.)*std::log1p(z*z/nu.value);
  }
  case Law::kNegBinomial: {
    // The rate relative to the shape decides which terms are small.
    const Positive shape(x[1], d.link_of(1));
    const double z = x[0] - shape.log, up = std::max(z, 0.) + std::log1p(std::exp(-std::abs(z)));
    return (y > 0. ? log_rising(shape.value, y) + y*(z - up) : 0.) - shape.value*up;
  }
  }
  throw std::domain_error("Invalid likelihood.");
}

} // namespace rows
} // namespace bt
#endif
