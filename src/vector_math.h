#ifndef BAYESTOOLS_VECTOR_MATH_H
#define BAYESTOOLS_VECTOR_MATH_H

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>

// Exponentials and logarithms of arrays, two values at a time. GCC and clang
// translate the vector types to SSE2 and NEON. The math library of Windows
// needs several times longer.
namespace bt {
namespace vec {

typedef double Real __attribute__((vector_size(16)));
typedef std::int64_t Whole __attribute__((vector_size(16)));
constexpr std::size_t kLanes = 2;

inline Real load(const double* x) {
  Real v;
  std::memcpy(&v, x, sizeof v);
  return v;
}
inline void store(Real v, double* x) { std::memcpy(x, &v, sizeof v); }
inline Real all(double x) { return Real{x, x}; }

// Adding this number rounds to an integer, which the last bits of the sum hold.
constexpr double kRound = 6755399441055744.;  // 1.5*2^52

// exp(x) for |x| <= 700, with the rational approximation of fdlibm
inline Real exp(Real x) {
  const Real shifted = x*1.44269504088896338700e+00 + kRound, k = shifted - kRound;
  const Real high = x - k*6.93147180369123816490e-01, low = k*1.90821492927058770002e-10, r = high - low, t = r*r;
  const Real c = r - t*(1.66666666666666019037e-01 + t*(-2.77777777770155933842e-03 + t*(6.61375632143793436117e-05 +
    t*(-1.65339022054652515390e-06 + t*4.13813679705723846039e-08))));
  const Real y = 1. - ((low - r*c/(2. - c)) - high);
  return reinterpret_cast<Real>((reinterpret_cast<Whole>(shifted) << 52) + reinterpret_cast<Whole>(y));
}

// log(x) for normal x > 0, with the polynomial of fdlibm
inline Real log(Real x) {
  const Whole first = reinterpret_cast<Whole>(all(7.07106781186547524401e-01)), one = reinterpret_cast<Whole>(all(1.));
  const Whole bits = reinterpret_cast<Whole>(x) + (one - first);
  // the power of two, and the rest between sqrt(1/2) and sqrt(2)
  const Whole power = ((bits >> 52) & 0x7ff) + reinterpret_cast<Whole>(all(kRound));
  const Real k = reinterpret_cast<Real>(power) - (kRound + 1023.);
  const Real f = reinterpret_cast<Real>((bits & 0x000fffffffffffffLL) + first) - 1.;
  const Real s = f/(2. + f), z = s*s, half = .5*f*f;
  const Real R = z*(6.666666666666735130e-01 + z*(3.999999999940941908e-01 + z*(2.857142874366239149e-01 + z*(2.222219843214978396e-01 +
    z*(1.818357216161805012e-01 + z*(1.531383769920937332e-01 + z*1.479819860511658591e-01))))));
  return k*6.93147180369123816490e-01 - ((half - (s*(half + R) + k*1.90821492927058770002e-10)) - f);
}

inline Real select(Whole yes, Real a, Real b) { return reinterpret_cast<Real>((yes & reinterpret_cast<Whole>(a)) | (~yes & reinterpret_cast<Whole>(b))); }

// log(1 + x) and 1 - exp(-x) for 0 <= x, with the digits of small x
inline Real log1p(Real x) {
  const Real y = 1. + x;
  return select(reinterpret_cast<Whole>(y == 1.), x, log(y)*x/(y - 1.));
}
inline Real complement(Real x) {
  const Real y = exp(-select(reinterpret_cast<Whole>(x > 700.), all(700.), x));
  return select(reinterpret_cast<Whole>(y == 1.), x, select(reinterpret_cast<Whole>(x > 1.), 1. - y, (y - 1.)*x/log(y)));
}

// log Gamma(x) for x > 0 is stirling(x + 8) - log(rising(x))
inline Real rising(Real x) { return x*(x + 1.)*(x + 2.)*(x + 3.)*((x + 4.)*(x + 5.)*(x + 6.)*(x + 7.)); }
inline Real stirling(Real x) {
  const Real r = 1./x, t = r*r;
  return (x - .5)*log(x) - x + 9.18938533204672741780e-01 +
    r*(1./12. - t*(1./360. - t*(1./1260. - t*(1./1680. - t*(1./1188. - t*(691./360360. - t*(1./156.)))))));
}

// Apply f to every element of 'x'
template <class F>
inline void map(F f, const double* x, std::size_t n, double* out) {
  std::size_t i = 0;
  for (; i + kLanes <= n; i += kLanes) store(f(load(x + i)), out + i);
  if (i < n) {
    double v[kLanes] = {x[i], x[i]};
    store(f(load(v)), v);
    out[i] = v[0];
  }
}

}  // namespace vec
}  // namespace bt
#endif
