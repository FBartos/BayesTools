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

// See bt::polya::unit().
inline double normal_cdf(double x) { return .5*std::erfc(-x/std::sqrt(2.)); }

// PG(1, c) by the alternating series method of Devroye.
// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Alternating series sampler for one Polya-Gamma unit
//'
//' `bt::polya::draw()` sums these units for small integer shapes.
//'
//' @section Model and estimand of one tilted unit:
//' For \eqn{W\sim\mathrm{PG}(1,c)} draw \eqn{X=4W} by the Devroye
//' method of Polson, Scott and Windle (2013, section 4). With
//' \eqn{z=|c|/2}, the density of \eqn{X} is
//' \eqn{\cosh(z)e^{-z^2 x/2}\sum_{n\ge0}(-1)^n a_n(x)}.
//'
//' @section Derivation:
//' 1. For \eqn{h=n+1/2} use the two series for `term`, switching at
//'    `t` \eqn{=0.64} so the terms decrease:
//'    \deqn{a_n(x)=\pi h\begin{cases}(2/(\pi x))^{3/2}e^{-2h^2/x},&x\le t,\\e^{-\pi^2h^2x/2},&x>t.\end{cases}}
//' 2. The tilted first term envelopes the sum. Above `t` its integral
//'    is \eqn{\pi e^{-rt}/(2r)} with `rate` \eqn{r=\pi^2/8+z^2/2}.
//'    Below `t` it is the truncated inverse Gaussian integral
//'    \deqn{2[e^{-z}\Phi((tz-1)/\sqrt t)+e^z\Phi(-(tz+1)/\sqrt t)].}
//'    `right` is the upper integral divided by their sum. For
//'    \eqn{z\ge30} the upper mass is treated as negligible.
//' 3. Draw above by a shifted exponential. Below, for \eqn{tz<1},
//'    the substitution \eqn{x=t/(1+te)^2} gives a density in \eqn{e>0}
//'    proportional to \eqn{\exp[-e-te^2/2-z^2x/2]}. Thin a unit
//'    exponential twice. Otherwise use an inverse Gaussian of mean
//'    \eqn{1/z} and shape one truncated above at `t`.
//' 4. Compare `level` uniform under the first term to the alternating
//'    partial sums. Odd partial sums bound below and even ones above.
//'    Accept below a lower bound and restart above an upper bound.
//'
//' @section What must not change:
//' The tilt cancels from the comparison. Divide the accepted draw by four.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-latent-rows.R`
//'
//' @param c Tilt.
//' @param rng Random generator.
//' @return One Polya-Gamma unit.
//' @name bt::polya::unit
//' @noRd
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
// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Unit-rate gamma variates
//'
//' Used for Polya-Gamma series terms, Student precisions, mixed Poisson
//' rates and the probit moment approximation.
//'
//' @section Model and estimand of a gamma draw:
//' For `shape` \eqn{a>0}, draw from
//' \eqn{f(t)=t^{a-1}e^{-t}/\Gamma(a)} on the positive half-line.
//'
//' @section Derivation:
//' 1. For \eqn{a<1/2}, multiply an independent \eqn{\Gamma(a+1,1)}
//'    by \eqn{U^{1/a}}. The latter is beta with parameters \eqn{a,1}.
//'    Integrating their product density gives
//'    \eqn{a t^{a-1}\int_t^\infty e^{-u}du/\Gamma(a+1)=f(t)}.
//' 2. Otherwise use the cubic proposal of Marsaglia and Tsang (2000).
//'    For standard normal \eqn{x}, `d` \eqn{=a-1/3},
//'    `c` \eqn{=1/\sqrt{9d}}, keep `s` \eqn{=1+cx>0} and put
//'    `v` \eqn{=s^3}. The Jacobian of \eqn{t=dv} is \eqn{3dcs^2}.
//'    Dividing by the normal density and scaling to one at zero gives
//'    \deqn{\log P(\mathrm{accept}\mid x)=x^2/2+d-dv+d\log v.}
//'    Its derivative in \eqn{s} is \eqn{-3d(s-1)^3/s}, so zero
//'    on the normal scale maximizes the ratio.
//'
//' @section What must not change:
//' A gamma draw with rate \eqn{r} requires division by \eqn{r}.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-latent-rows.R`
//'
//' @param shape Positive shape.
//' @param rng Random generator.
//' @return A gamma draw at rate one.
//' @name bt::polya::gamma
//' @noRd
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
// See bt::polya::draw().
inline int terms(double b) { return b < 4. ? 7 : static_cast<int>(std::ceil(std::pow(2240.*b, .2))); }

struct Tail { double shape, rate; };

// One Gamma variable with the mean and variance of all further terms, which
// are the mean tanh(c/2) / (2c) and variance (sinh(c) - c) / (4 c^3 cosh(c/2)^2)
// of PG(1, c) without the first terms. The skewness of the sum is then
// within 3e-4 of the exact one for every b and c that use it. Below one, the
// moments at zero avoid the cancellation and are as accurate.
// See bt::polya::draw().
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

// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Polya-Gamma weights for log odds
//'
//' `bt::reduced::RowLaw::draw()` uses these weights in binomial and
//' negative binomial rows (Polson, Scott and Windle, 2013).
//'
//' @section Model and estimand of the conditional Polya-Gamma weight:
//' For positive shape \eqn{b} and tilt \eqn{c}, the target law is
//' \deqn{W=\sum_{k\ge1}G_k/r_k(c),\quad G_k\sim\Gamma(b,1)\ \mathrm{independently},\quad r_k(c)=2\pi^2(k-1/2)^2+c^2/2.}
//' Its Laplace transform is
//' \eqn{[\cosh(c/2)/\cosh(\sqrt{c^2+2t}/2)]^b} by the product for
//' cosh. This is the tilt by \eqn{\exp(-c^2W/2)} of the zero-tilt law.
//'
//' @section Derivation:
//' 1. Set \eqn{t=x^2/2} at zero tilt. Factoring the logistic denominator
//'    as \eqn{2e^{x/2}\cosh(x/2)} gives
//'    \deqn{\frac{e^{yx}}{(1+e^x)^b}=2^{-b}e^{(y-b/2)x}E_0[e^{-Wx^2/2}].}
//'    Thus the conditional weight at predictor \eqn{x} has tilt \eqn{x}.
//'    Shapes add by multiplication of transforms. For \eqn{b\le4}
//'    draw each whole unit by `bt::polya::unit()` and retain the fraction.
//' 2. For remaining shape \eqn{b}, `terms` sets the explicit prefix
//'    length from the original shape. `tail` matches the remaining
//'    moments at \eqn{u=|c|} if \eqn{|c|\ge1}, else zero. Differentiating
//'    the log transform twice gives the unit mean and variance
//'    \deqn{M=\tanh(u/2)/(2u),\qquad V=(\sinh u-u)/(4u^3\cosh^2(u/2)),}
//'    with limits \eqn{1/4,1/24}. Subtract prefix sums of
//'    \eqn{1/r_k(u)} and \eqn{1/r_k(u)^2} to obtain `first` \eqn{m}
//'    and `second` \eqn{v}. Match a gamma to mean \eqn{bm} and variance
//'    \eqn{bv}, then tilt this approximation to the requested argument:
//'    \deqn{\mathrm{shape}=bm^2/v,\qquad \mathrm{rate}=m/v+(c^2-u^2)/2.}
//' 3. When \eqn{\max(b,1)e^{-|c|}<10^{-5}}, retaining only the leading
//'    exponentials in the transform gives
//'    \eqn{\exp[b(|c|-\sqrt{c^2+2t})/2]}. This is inverse Gaussian with
//'    mean \eqn{\mu=b/(2|c|)} and shape \eqn{\lambda=b^2/4}.
//'    For this and the unit sampler, solve
//'    \eqn{\lambda(X-\mu)^2/(\mu^2 X)=Z^2} for standard normal \eqn{Z}.
//'    With \eqn{y=\mu Z^2/\lambda}, the small root is
//'    \eqn{x=2\mu/(2+y+\sqrt{y(4+y)})}. The inverse Gaussian density
//'    times the inverse derivative at each root gives relative weights
//'    \eqn{\mu:x} for \eqn{x,\mu^2/x}.
//'
//' @section What must not change:
//' Retain fractional shape. Moment matching and the inverse Gaussian
//' limit approximate the infinite series. Matching two moments does
//' not fix skewness.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-latent-rows.R`
//' * `tests/testthat/test-latent-sampler.R`
//' * `maths/checks/row-identities.wl`
//'
//' @param b Positive shape.
//' @param c Tilt, used through its absolute value.
//' @param terms Number of explicit terms in the series branch.
//' @param rng Random generator.
//' @return A conditional weight.
//' @name bt::polya::draw
//' @noRd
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
