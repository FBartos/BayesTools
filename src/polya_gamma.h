#ifndef BAYESTOOLS_POLYA_GAMMA_H
#define BAYESTOOLS_POLYA_GAMMA_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

// Polya-Gamma variables (Polson, Scott and Windle 2013). For w ~ PG(b, 0),
//   exp(x)^y / (1 + exp(x))^b = 2^-b exp((y - b/2) x) E[exp(-w x^2 / 2)],
// so that a binomial likelihood with a logit link is Gaussian in x given w,
// and w given x is PG(b, x). An infinite sum defines PG(b, x) for any b > 0:
//   sum_k G_k,  G_k ~ Gamma(b, rate = 2 pi^2 (k - 1/2)^2 + x^2/2).
namespace bt {
namespace polya {

constexpr double kPi = 3.141592653589793238462643383279502884;

inline double normal_cdf(double x) { return .5*std::erfc(-x/std::sqrt(2.)); }

// PG(1, c) by the alternating series method of Devroye.
template<class RNG>
double unit(double c, RNG& rng) {
  constexpr double t = .64;
  const double z = .5*std::abs(c), rate = kPi*kPi/8. + .5*z*z;
  // Probability of the exponential piece above t. It vanishes for large z.
  double right = 0.;
  if (z < 30.) {
    const double root = std::sqrt(1./t), above = .5*kPi/rate*std::exp(-rate*t);
    const double below = 2.*(std::exp(-z)*normal_cdf(root*(t*z - 1.)) + std::exp(z)*normal_cdf(-root*(t*z + 1.)));
    right = above/(above + below);
  }
  for (;;) {
    double x;
    if (rng.uniform() < right) {
      x = t + rng.exponential()/rate;
    } else if (z*t < 1.) {
      // Inverse Gaussian with mean 1/z restricted to (0, t)
      do {
        double e;
        do { e = rng.exponential(); } while (e*e > 2.*rng.exponential()/t);
        x = t/((1. + t*e)*(1. + t*e));
      } while (std::log(rng.uniform()) > -.5*z*z*x);
    } else {
      const double mean = 1./z;
      do {
        const double normal = rng.normal(), y = mean*normal*normal;
        x = 2.*mean/(2. + y + std::sqrt(y*(4. + y)));
        if (rng.uniform() > mean/(mean + x)) x = mean*mean/x;
      } while (x > t);
    }
    const auto term = [&](int n) {
      const double h = n + .5;
      return x > t ? kPi*h*std::exp(-.5*h*h*kPi*kPi*x) :
        kPi*h*std::pow(2./(kPi*x), 1.5)*std::exp(-2.*h*h/x);
    };
    double sum = term(0);
    const double level = rng.uniform()*sum;
    for (int n = 1;; ++n) {
      sum += n % 2 ? -term(n) : term(n);
      if (n % 2 ? level <= sum : level > sum) {
        if (n % 2) return .25*x;
        break;
      }
    }
  }
}

// Gamma(shape, 1) by Marsaglia and Tsang (2000)
template<class RNG>
double gamma(double shape, RNG& rng) {
  if (shape < .5) return gamma(shape + 1., rng)*std::exp(-rng.exponential()/shape);
  const double d = shape - 1./3., c = 1./std::sqrt(9.*d);
  for (;;) {
    const double x = rng.normal(), s = 1. + c*x;
    if (!(s > 0.)) continue;
    const double v = s*s*s;
    if (std::log(rng.uniform()) < .5*x*x + d - d*v + d*std::log(v)) return d*v;
  }
}

// Number of terms that are drawn one by one for the shape b
inline int terms(double b) { return b < 4. ? 7 : static_cast<int>(std::ceil(std::pow(2240.*b, .2))); }

struct Tail { double shape, rate; };

// One Gamma variable with the mean and variance of all further terms, which
// are the mean tanh(c/2) / (2c) and variance (sinh(c) - c) / (4 c^3 cosh(c/2)^2)
// of PG(1, c) without the first terms. The skewness of the sum is then
// within 3e-4 of the exact one for every b and c that use it. Below one, the
// moments at zero avoid the cancellation and are as accurate.
inline Tail tail(double b, int terms, double c) {
  const double at = c < 1. ? 0. : c, e = std::exp(-at);
  double first = at > 0. ? (1. - e)/((1. + e)*2.*at) : .25;
  double second = at > 0. ? (1. - e*e - 2.*at*e)/(2.*at*at*at*(1. + e)*(1. + e)) : 1./24.;
  for (int k = 1; k <= terms; ++k) {
    const double h = 1./(2.*kPi*kPi*(k - .5)*(k - .5) + .5*at*at);
    first -= h;
    second -= h*h;
  }
  const double rate = first/second;
  return {b*first*rate, rate + .5*(c*c - at*at)};
}

constexpr double kExact = 4.;   // shape up to which the exact sampler of whole units is faster

template<class RNG>
double draw(double b, double c, int terms, RNG& rng) {
  if (!std::isfinite(c)) throw std::domain_error("The linear predictor is not representable.");
  c = std::abs(c);
  double sum = 0.;
  if (b <= kExact) {
    for (int i = 0; i < static_cast<int>(b); ++i) sum += unit(c, rng);
    b -= std::floor(b);
    if (!(b > 0.)) return sum;
  }
  // The transform (cosh(c/2) / cosh(s/2))^b, s^2 = c^2 + 2t, is that of an
  // inverse Gaussian variable up to a factor within b exp(-c) of one. The
  // mean and variance have relative errors of 2 exp(-c) and 2(c + 1) exp(-c).
  if (std::max(b, 1.)*std::exp(-c) < 1e-5) {
    const double mean = .5*b/c, normal = rng.normal(), y = 2.*normal*normal/(b*c);
    const double x = 2.*mean/(2. + y + std::sqrt(y*(4. + y)));
    return sum + (rng.uniform() > mean/(mean + x) ? mean*(mean/x) : x);
  }
  for (int k = 1; k <= terms; ++k) sum += gamma(b, rng)/(2.*kPi*kPi*(k - .5)*(k - .5) + .5*c*c);
  const Tail rest = tail(b, terms, c);
  return sum + gamma(rest.shape, rng)/rest.rate;
}

} // namespace polya
} // namespace bt
#endif
