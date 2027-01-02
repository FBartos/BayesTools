#ifndef BAYESTOOLS_ROW_FAMILIES_H
#define BAYESTOOLS_ROW_FAMILIES_H

#include "latent_rows.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

// Row likelihoods given predictors and scalars. The family determines the
// meaning and link of mu, the first parameter. For averaged Gaussian rows
// Data::gather() normalizes the scales before applying the precision weights.
namespace bt {
namespace rows {

enum class Law {
  kGaussian = 1, kStudent, kNegBinomial, kGamma, kInverseGaussian, kBeta, kBetaBinomial,
  kZeroInflatedPoisson, kZeroInflatedNegBinomial, kHurdlePoisson, kHurdleNegBinomial, kCloglog, kCumulativeLogit, kCumulativeProbit
};
constexpr std::size_t kLaws = 14;
enum class Link { kNone = 0, kLog, kLogMinusOne, kLogit, kLogAverage };

constexpr double kLogTwoPi = 1.837877066409345483560659472811235279;
constexpr double kLogPi = 1.144729885849400174143427351353058712;

// log Gamma(a + b) - log Gamma(a) without the rounding error of two large terms
// See bt::rows::log_density() for the likelihood and constants.
inline double log_rising(double a, double b) {
  if (a < 1000.) return std::lgamma(a + b) - std::lgamma(a);
  return (a + b - .5)*std::log1p(b/a) + b*(std::log(a) - 1.) + (1./(a + b) - 1./a)/12.;
}

// The data of one JAGS constant: law, rows, parameters, their links and
// sources, and for each row its response, its size (a weight, a number of
// trials, or a function of the response) and the part of its log density that
// no parameter changes. The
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
    if (code < 1 || code > kLaws || !m || length(n, m) != available) throw std::domain_error("Invalid data of a likelihood.");
    law = static_cast<Law>(code);
    link = v + kHeader;
    source = link + m;
    y = source + m;
    size = y + n;
    constant = size + n;
  }

  // The gathered value of an SD with an average is its logarithm.
  Link link_of(std::size_t j) const { return averaged(j) ? Link::kLog : static_cast<Link>(static_cast<int>(link[j])); }
  bool averaged(std::size_t j) const { return static_cast<Link>(static_cast<int>(link[j])) == Link::kLogAverage; }
  bool cumulative() const { return law == Law::kCumulativeLogit || law == Law::kCumulativeProbit; }


  // The predictors of all parameters by rows, from the stacked linear
  // predictors and the scalars
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Parameters of each observation
  //'
  //' Gathers parameters for `bt_row_loglik()` and the JAGS likelihood.
  //'
  //' @section Model and estimand of the Gaussian scale with an average:
  //' Let \eqn{y_i\sim N(\mu_i,\sigma_i^2/w_i)} conditionally, with
  //' \eqn{w_i} from `size`. For `average` \eqn{A>0}, preserve the log
  //' scale differences \eqn{x_i-x_j} while enforcing
  //' \deqn{\sum_i w_i\sigma_i^2=A^2\sum_i w_i.}
  //' For other parameters simply recover the supplied predictor or scalar.
  //'
  //' @section Derivation:
  //' 1. Write \eqn{\log\sigma_i=x_i+c}. Substitution gives `shift`
  //'    \deqn{c=\log A-\tfrac12\log\left[\sum_i w_i e^{2x_i}/\sum_i w_i\right].}
  //' 2. `scalar[0]` holds \eqn{\log A}. `log_average` subtracts
  //'    `top` \eqn{=\max x_i} inside the exponent and adds it back after
  //'    halving the logarithm. `out` then holds the actual log scales.
  //'
  //' @section What must not change:
  //' Average the unadjusted squared scales with weights before dividing
  //' by the observation weights to get the sampling variances.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-rows.R`
  //' * `tests/testthat/test-maths-likelihood-kernels.R`
  //'
  //' @param eta,length Stacked predictors and their length.
  //' @param scalar,scalars Encoded constants and their number.
  //' @param out Destination in row order.
  //' @return Fills `out` with all parameters of each row.
  //' @noRd
  void gather(const double* eta, std::size_t length, const double* scalar, std::size_t scalars, std::vector<double>& out) const {
    out.resize(n*m);
    for (std::size_t j = 0; j < m; ++j) {
      const bool own = source[j] > 0.;
      const std::size_t s = static_cast<std::size_t>(std::abs(source[j])) - 1;
      if (own ? (s + 1)*n > length : s >= scalars) throw std::domain_error("A parameter of the likelihood is missing.");
      for (std::size_t i = 0; i < n; ++i) out[i*m + j] = own ? eta[s*n + i] : scalar[s];
      if (!averaged(j)) continue;
      // The first scalar is the logarithm of the average SD.
      if (!own || !scalars) throw std::domain_error("The average of a parameter of the likelihood is missing.");
      const double shift = scalar[0] - log_average(eta + s*n);
      for (std::size_t i = 0; i < n; ++i) out[i*m + j] += shift;
    }
  }

  // Half the logarithm of the weighted average of exp(2 x)
  // Weighted scale normalization in bt::rows::Data::gather().
  double log_average(const double* x) const {
    const double top = *std::max_element(x, x + n);
    double sum = 0., all = 0.;
    for (std::size_t i = 0; i < n; ++i) {
      sum += size[i]*std::exp(2.*(x[i] - top));
      all += size[i];
    }
    return top + .5*std::log(sum/all);
  }
};

// The part of the log density of a row that depends on the data only. The
// size of a gamma or inverse Gaussian response is its logarithm. A beta
// response y enters as log(y) and log(1 - y).
// See bt::rows::log_density() for the likelihood and constants.
inline double constant(Law law, double y, double size) {
  switch (law) {
  case Law::kGaussian: return .5*(std::log(size) - kLogTwoPi);
  case Law::kStudent: return -.5*kLogPi;
  case Law::kNegBinomial: case Law::kZeroInflatedPoisson: case Law::kZeroInflatedNegBinomial: case Law::kHurdlePoisson:
  case Law::kHurdleNegBinomial: return -std::lgamma(y + 1.);
  case Law::kGamma: return -size;
  case Law::kInverseGaussian: return -.5*kLogTwoPi - 1.5*size;
  case Law::kBeta: return -y - size;
  case Law::kCumulativeLogit: case Law::kCumulativeProbit: return 0.;
  case Law::kBetaBinomial: case Law::kCloglog: return std::lgamma(size + 1.) - std::lgamma(y + 1.) - std::lgamma(size - y + 1.);
  }
  throw std::domain_error("Invalid likelihood.");
}

// A positive parameter and its logarithm
struct Positive {
  double value, log;
  // See bt::rows::log_density() for the likelihood and constants.
  Positive(double eta, Link link) : value(std::exp(eta)), log(eta) {
    if (link == Link::kLogMinusOne) {
      log = std::log1p(value);
      value += 1.;
    }
  }
};

// log(1 + exp(x)) and log(1 - exp(-x)) for x > 0
// See bt::rows::log_density() for the likelihood and constants.
inline double softplus(double x) { return std::max(x, 0.) + std::log1p(std::exp(-std::abs(x))); }
// See bt::rows::log_density() for the likelihood and constants.
inline double log_complement(double x) { return x > .6931471805599453 ? std::log1p(-std::exp(-x)) : std::log(-std::expm1(-x)); }

// The logarithms of a probability and of its complement
struct Probability {
  double yes, no;
  // See bt::rows::log_density() for the likelihood and constants.
  Probability(double eta, Link link) : yes(link == Link::kLogit ? -softplus(-eta) : eta), no(link == Link::kLogit ? -softplus(eta) : log_complement(-eta)) {}
};

// a log(a) - a - log Gamma(a)
// See bt::rows::log_density() for the likelihood and constants.
inline double gamma_kernel(double a, double log_a) {
  return a < 1000. ? a*(log_a - 1.) - std::lgamma(a) : .5*(log_a - kLogTwoPi) - 1./(12.*a);
}

// Counts with the log mean m, without -log(y!)
// See bt::rows::log_density() for the likelihood and constants.
inline double log_poisson(double y, double m) { return (y > 0. ? y*m : 0.) - std::exp(m); }
// See bt::rows::log_density() for the likelihood and constants.
inline double log_negbinomial(double y, double m, const Positive& shape) {
  // The rate relative to the shape decides which terms are small.
  const double z = m - shape.log, up = softplus(z);
  return (y > 0. ? log_rising(shape.value, y) + y*(z - up) : 0.) - shape.value*up;
}
// 'zero' and 'own' are the log densities of no count and of y
// See bt::rows::log_density() for the likelihood and constants.
inline double inflated(double y, double zero, double own, const Probability& extra) {
  if (y > 0.) return extra.no + own;
  const double other = extra.no + zero, top = std::max(extra.yes, other);
  return top + std::log1p(std::exp(std::min(extra.yes, other) - top));
}
// See bt::rows::log_density() for the likelihood and constants.
inline double hurdle(double y, double zero, double own, double m, const Probability& none) {
  // The probability of a count is the mean if the mean is tiny, also below the smallest double.
  return y > 0. ? none.no + own - (zero < -1e-290 ? log_complement(-zero) : m) : none.yes;
}

// log(F(high) - F(low)) of the logistic or normal distribution function
// See bt::rows::log_density() for the likelihood and constants.
inline double log_interval(double low, double high, bool logit) {
  if (!(high > low)) return -HUGE_VAL;
  if (logit) return log_complement(high - low) - softplus(-high) - softplus(low);
  if (low > 0.) {
    std::swap(low, high);
    low = -low;
    high = -high;
  }
  const double top = reduced::log_cdf(high);
  return top + log_complement(top - reduced::log_cdf(low));
}

// Log density of row i without its constant given the predictors of the row
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Conditional laws of distributional regression
//'
//' Shared by `bt_row_loglik()`, the JAGS graph and predictor updates.
//'
//' @section Model and estimand of a normalized observation:
//' Condition on one row's parameters in `bt_rows()`. The target is its
//' log density or mass on the original response scale. Return the part
//' that remains after removing the data term `constant` \eqn{C}.
//' Write \eqn{m} for the location, mean or base count mean and \eqn{a}
//' for `shape`. Gaussian and Student responses use identity location
//' and scale \eqn{\sigma}. Positive responses and base counts use
//' \eqn{m=e^{x_0}}. Beta proportions use \eqn{m=\mathrm{logit}^{-1}(x_0)}.
//' The binomial with complementary log-log link has
//' \eqn{p=1-\exp(-e^{x_0})}. Ordinal location is \eqn{x_0}.
//' Predictors for positive parameters use log links except that Student
//' \eqn{\nu=1+e^{x_2}}. A scalar \eqn{\nu>0} admits \eqn{\nu\le1},
//' where the mean is undefined. Extra zero probabilities use log odds.
//' `Positive` and `Probability` read non-threshold scalars as logarithms.
//'
//' @section Derivation:
//' 1. For Gaussian weight \eqn{d}, standardize by \eqn{\sigma/\sqrt d}.
//'    For Student errors standardize by \eqn{\sigma}. With
//'    \eqn{z=(y-m)/\sigma} and \eqn{R(a,b)=\log\Gamma(a+b)-\log\Gamma(a)},
//'    the full scores including the scale Jacobians are
//'    \deqn{\ell_N=\underbrace{\tfrac12\log[d/(2\pi)]}_{C}-\log\sigma-dz^2/2,}
//'    \deqn{\ell_t=\underbrace{-\tfrac12\log\pi}_{C}+R(\nu/2,1/2)-\tfrac12\log\nu-\log\sigma-\tfrac{\nu+1}{2}\log(1+z^2/\nu).}
//' 2. Gamma shape \eqn{a} and rate \eqn{a/m} give density
//'    \eqn{(a/m)^a y^{a-1}\exp(-ay/m)/\Gamma(a)}. With `r`
//'    \eqn{=\log(y/m)}, collect terms as
//'    \deqn{\ell=\underbrace{-\log y}_{C}+[a\log a-a-\log\Gamma(a)]+a[r-(e^r-1)].}
//'    For the inverse Gaussian of mean \eqn{m} and variance \eqn{m^3/a},
//'    replace \eqn{(y-m)^2/m^2} by the square of `r` \eqn{=y/m-1}:
//'    \deqn{\ell=\underbrace{-\tfrac12\log(2\pi y^3)}_{C}+\tfrac12\log a-ar^2/(2y).}
//' 3. Put \eqn{\alpha=m\phi,\ \beta=(1-m)\phi}. The beta density
//'    \eqn{y^{\alpha-1}(1-y)^{\beta-1}/B(\alpha,\beta)} gives
//'    \deqn{\ell=\underbrace{-\log y-\log(1-y)}_{C}+\alpha\log y+\beta\log(1-y)-\log B(\alpha,\beta).}
//'    For beta-binomial data integrate the binomial mass over that beta
//'    probability. The resulting beta function ratio gives, for `size` \eqn{n},
//'    \deqn{\ell=\underbrace{\log\binom{n}{y}}_{C}+R(\alpha,y)+R(\beta,n-y)-R(\phi,n).}
//'    The complementary log-log binomial has the same \eqn{C} plus
//'    \eqn{y\log p-(n-y)e^{x_0}} since \eqn{\log(1-p)=-e^{x_0}}.
//'    Direct exponentiation can give `NaN` on overflow when \eqn{y=n}
//'    or \eqn{-\infty} on underflow when \eqn{y>0}, even though the
//'    failure term vanishes for \eqn{y=n} and \eqn{\log p\sim x_0} as
//'    \eqn{x_0\to-\infty}.
//' 4. Write \eqn{f} for the base count mass. Poisson gives
//'    \eqn{\log f(y)=-\log(y!)+yx_0-m}. Negative binomial has
//'    variance \eqn{m+m^2/a}. Its count and shape factors are
//'    \eqn{[m/(m+a)]^y[a/(m+a)]^a}. Thus for `z` \eqn{=x_0-\log a}
//'    and `up` \eqn{=\log(1+e^z)},
//'    \deqn{\log f(y)=\underbrace{-\log(y!)}_{C}+R(a,y)+y(z-\mathrm{up})-a\,\mathrm{up}.}
//'    `inflated` mixes a point mass at zero with this Poisson or negative
//'    binomial law. `hurdle` conditions the base count on being positive.
//'    For probability \eqn{p} (`zi` or `hu`) their masses are
//'    \deqn{p\,1_{y=0}+(1-p)f(y),\qquad p\,1_{y=0}+(1-p)1_{y>0}f(y)/[1-f(0)].}
//'    The omitted factorial is one at zero. `log_complement` computes
//'    \eqn{\log(1-e^{-x})} and `softplus` computes \eqn{\log(1+e^x)}.
//' 5. For ordered categories set \eqn{\tau_0=-\infty,\tau_K=\infty}.
//'    The cumulative probability uses logistic or normal CDF \eqn{F}
//'    at \eqn{h_k=\mathrm{disc}(\tau_k-x_0)} with \eqn{\mathrm{disc}=e^{x_1}}.
//'    Subtraction gives \eqn{F(h_k)-F(h_{k-1})} and \eqn{C=0}.
//'    For `low` \eqn{=l} and `high` \eqn{=h}, the logistic difference
//'    factors as \eqn{F(h)F(-l)(1-e^{l-h})}. For probit, reflect a
//'    positive interval before subtracting CDFs on the log scale.
//' 6. `log_rising` and `gamma_kernel` use Stirling's expansion from
//'    \eqn{a=1000}. Insert
//'    \eqn{\log\Gamma(a)\simeq(a-1/2)\log a-a+\log(2\pi)/2+1/(12a)}
//'    and collect the log ratio as \eqn{\log(1+b/a)} in \eqn{R}.
//'
//' @section What must not change:
//' Add \eqn{C} exactly once. Out-of-order thresholds give zero likelihood
//' for the whole model. Hurdle normalization applies only to positive counts.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-rows.R`
//' * `tests/testthat/test-maths-likelihood-kernels.R`
//'
//' @param d Response data, family and links.
//' @param i Zero-based row.
//' @param x Gathered parameters of that row.
//' @return Log density or log mass minus its data constant.
//' @noRd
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
  case Law::kNegBinomial: return log_negbinomial(y, x[0], Positive(x[1], d.link_of(1)));
  case Law::kGamma: {
    const Positive shape(x[1], d.link_of(1));
    const double r = d.size[i] - x[0];
    return gamma_kernel(shape.value, shape.log) + shape.value*(r - std::expm1(r));
  }
  case Law::kInverseGaussian: {
    const Positive shape(x[1], d.link_of(1));
    const double r = std::expm1(d.size[i] - x[0]);
    return .5*shape.log - .5*shape.value*r*r/y;
  }
  case Law::kBeta: {
    const Positive phi(x[1], d.link_of(1));
    const Probability mean(x[0], Link::kLogit);
    const double a = phi.value*std::exp(mean.yes), b = phi.value*std::exp(mean.no);
    return std::lgamma(phi.value) - std::lgamma(a) - std::lgamma(b) + a*y + b*d.size[i];
  }
  case Law::kBetaBinomial: {
    const Positive phi(x[1], d.link_of(1));
    const Probability mean(x[0], Link::kLogit);
    const double rest = d.size[i] - y;
    return (y > 0. ? log_rising(phi.value*std::exp(mean.yes), y) : 0.) + (rest > 0. ? log_rising(phi.value*std::exp(mean.no), rest) : 0.) -
      log_rising(phi.value, d.size[i]);
  }
  case Law::kZeroInflatedPoisson: return inflated(y, log_poisson(0., x[0]), log_poisson(y, x[0]), Probability(x[1], d.link_of(1)));
  case Law::kHurdlePoisson: return hurdle(y, log_poisson(0., x[0]), log_poisson(y, x[0]), x[0], Probability(x[1], d.link_of(1)));
  case Law::kZeroInflatedNegBinomial: case Law::kHurdleNegBinomial: {
    const Positive shape(x[1], d.link_of(1));
    const Probability extra(x[2], d.link_of(2));
    const double zero = log_negbinomial(0., x[0], shape), own = y > 0. ? log_negbinomial(y, x[0], shape) : zero;
    return d.law == Law::kHurdleNegBinomial ? hurdle(y, zero, own, x[0], extra) : inflated(y, zero, own, extra);
  }
  case Law::kCloglog: {
    const double rate = std::exp(x[0]);
    return (y > 0. ? y*log_complement(rate) : 0.) - (d.size[i] - y)*rate;
  }
  case Law::kCumulativeLogit: case Law::kCumulativeProbit: {
    // Category k lies between the thresholds k - 1 and k.
    const bool logit = d.law == Law::kCumulativeLogit;
    const std::size_t k = static_cast<std::size_t>(y), last = d.m - 1;
    for (std::size_t j = 3; j < d.m; ++j) if (!(x[j] > x[j - 1])) return -HUGE_VAL;
    const double scale = std::exp(x[1]);
    const double low = k > 1 ? scale*(x[k] - x[0]) : 0., high = k < last ? scale*(x[k + 1] - x[0]) : 0.;
    if (k == 1) return logit ? -softplus(-high) : reduced::log_cdf(high);
    if (k == last) return logit ? -softplus(low) : reduced::log_cdf(-low);
    return log_interval(low, high, logit);
  }
  }
  throw std::domain_error("Invalid likelihood.");
}

} // namespace rows
} // namespace bt
#endif
