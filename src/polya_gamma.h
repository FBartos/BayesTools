#ifndef BAYESTOOLS_POLYA_GAMMA_H
#define BAYESTOOLS_POLYA_GAMMA_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

// Polya-Gamma variables (Polson, Scott and Windle 2013). For w ~ PG(b, 0),
//   exp(x)^y / (1 + exp(x))^b = 2^-b exp((y - b/2) x) E[exp(-w x^2 / 2)],
// so that a binomial likelihood with a logit link is Gaussian in x given w,
// and w given x is PG(b, x). An infinite sum defines PG(b, x):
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

template<class RNG>
double gamma(double shape, RNG& rng) {
  const double d = shape - 1./3., c = 1./std::sqrt(9.*d);
  for (;;) {
    const double x = rng.normal(), s = 1. + c*x;
    if (!(s > 0.)) continue;
    const double v = s*s*s;
    if (std::log(rng.uniform()) < .5*x*x + d - d*v + d*std::log(v)) return d*v;
  }
}

// Number of terms that are drawn one by one for b trials. One Gamma
// variable has the mean and variance of the rest. The log likelihood that
// this mixture represents differs from the binomial one by less than
// 4.8e-7 b x^6 / terms^5, which is 1e-5 at |x| = 6.
inline int terms(double b) { return static_cast<int>(std::ceil(std::pow(2240.*b, .2))); }

struct Tail { double shape, rate; };

inline Tail tail(double b, int terms) {
  double first = .5*kPi*kPi, second = kPi*kPi*kPi*kPi/6.;
  for (int k = 1; k <= terms; ++k) {
    const double h = 1./((k - .5)*(k - .5));
    first -= h;
    second -= h*h;
  }
  const double scale = 1./(2.*kPi*kPi), rate = first/(scale*second);
  return {b*scale*first*rate, rate};
}

constexpr double kExact = 4.;   // trials up to which the exact sampler is faster

// 'rest' is tail(b, terms(b)) when b > kExact.
template<class RNG>
double draw(double b, double c, int terms, const Tail& rest, RNG& rng) {
  if (!std::isfinite(c)) throw std::domain_error("The linear predictor is not representable.");
  double sum = 0.;
  if (b <= kExact) {
    for (int i = 0; i < static_cast<int>(b); ++i) sum += unit(c, rng);
    return sum;
  }
  const double tilt = .5*c*c;
  for (int k = 1; k <= terms; ++k) sum += gamma(b, rng)/(2.*kPi*kPi*(k - .5)*(k - .5) + tilt);
  return sum + gamma(rest.shape, rng)/(rest.rate + tilt);
}

} // namespace polya
} // namespace bt
#endif
