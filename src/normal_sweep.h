#ifndef BAYESTOOLS_NORMAL_SWEEP_H
#define BAYESTOOLS_NORMAL_SWEEP_H

#include "budget_sweep.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <vector>

// See `Sweep::run()` for the prior, state and conditional posterior.
namespace bt {
namespace normal {

using budget::Quadratic;
using budget::kInf;

struct Column {
  std::size_t at = 0;          // design column
  double base = 1., mean = 0.; // prior SD with all scales at one, and mean
                               // An infinite SD of an ungated column is a flat prior.
  bool raw = false;            // prior of beta rather than beta/sd
};

struct Unit {
  std::vector<std::size_t> columns;
  bool gated = false;
};

// See `Scale::log_density()` for the auxiliary multipliers.
struct Scale {
  std::vector<std::size_t> columns;
  double df = 0.;
  bool laplace = false;
  bool latent() const { return laplace || df > 0.; }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Mixing precision of a Student or Laplace coefficient
  //'
  //' Augments one slab for `Sweep::run()`.
  //'
  //' @section Model and estimand of a latent scale:
  //' After removing the location and all other scales, `z` has the Student
  //' law of `prior()` with `df` \eqn{\nu} or the unit variance Laplace law.
  //' Write \eqn{z\mid v\sim N(0,v)}, \eqn{v=e^{2t}} with `at` \eqn{t}.
  //' Preserve the joint law of the slab and its precision \eqn{\lambda=1/v}.
  //'
  //' @section Derivation:
  //' 1. Student mixing gives \eqn{\lambda\sim\mathrm{Gamma}(a,a)} in shape
  //'    and rate with \eqn{a=\nu/2}. Multiplying by the normal density gives
  //'    \eqn{\lambda\mid z\sim\mathrm{Gamma}(a+1/2,a+z^2/2)}.
  //'    With \eqn{|d\lambda/dt|=2\lambda} the prior density of `at` is
  //'    \deqn{p(t)=2a^a\exp(-\nu t-a e^{-2t})/\Gamma(a).}
  //' 2. For Laplace, \eqn{v\sim\mathrm{Exp}(1)} gives
  //'    \eqn{p(t)=2\exp(2t-e^{2t})}. Integrating the normal gives
  //'    \eqn{p(z)=\exp(-\sqrt{2}|z|)/\sqrt{2}}. Thus
  //'    \deqn{p(v\mid z)=\frac{\exp(-v-z^2/(2v)+\sqrt{2}|z|)}{\sqrt{\pi v}}.}
  //' 3. Multiply by \eqn{|dv/d\lambda|=\lambda^{-2}} for the inverse
  //'    Gaussian with mean \eqn{1/u}, shape 2, for \eqn{u=|z|/\sqrt{2}>0}.
  //'    In `draw` the two roots for \eqn{v} solve
  //'    \eqn{(v-u)^2=4yv}, \eqn{4y\sim\chi^2_1}. The larger `root` \eqn{r}
  //'    has probability \eqn{r/(r+u)}, otherwise take \eqn{u^2/r}
  //'    (Michael, Schucany and Haas, 1976). At \eqn{z=0} take \eqn{4y}.
  //'
  //' @section What must not change:
  //' `log_density` drops only constants in the log SD. The draw with `z`
  //' conditions on the current slab, even for an inactive auxiliary value.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-normal-sweep.R`
  //' * `tests/testthat/test-maths-normal-scales.R`
  //' @noRd
  double log_density(double at) const {
    return laplace ? 2.*at - std::exp(2.*at) : -df*at - .5*df*std::exp(-2.*at);
  }
  // See `Scale::log_density()` for the unconditional law.
  template<class RNG>
  double draw(RNG& rng) const {
    return laplace ? .5*std::log(rng.exponential()) : -.5*(budget::log_gamma_draw(.5*df, rng) - std::log(.5*df));
  }
  // See `Scale::log_density()` for the conditional law.
  template<class RNG>
  double draw(double z, RNG& rng) const {
    if (!laplace) return -.5*(budget::log_gamma_draw(.5*(df + 1.), rng) - std::log(.5*(df + z*z)));
    const double t = std::abs(z)/std::sqrt(2.), normal = rng.normal(), y = .25*normal*normal;
    const double root = t + y + std::sqrt(y*(2.*t + y));
    return .5*std::log(rng.uniform()*(root + t) < root ? root : t*t/root);
  }
};

struct Prior {
  std::vector<Column> columns;
  std::vector<Unit> units;
  std::vector<Scale> scales;
  std::vector<double> gram;    // H by column, or empty for the identity
  std::size_t gated() const {
    return std::count_if(units.begin(), units.end(), [](const Unit& u) { return u.gated; });
  }
};

struct State {
  std::vector<char> open;          // by unit
  std::vector<double> log_scale;   // by scale
  // Coordinate of the columns, (value - mean)/base without other scales than
  // a latent one, and else in units of these scales. It determines a latent
  // scale. Closed ones follow the prior.
  std::vector<double> latent;
};

// Lower factor and log determinant for `Sweep::gain()` and `Sweep::run()`.
inline double cholesky(std::vector<double>& A, std::size_t q) {
  double answer = 0.;
  for (std::size_t c = 0; c < q; ++c) for (std::size_t d = 0; d <= c; ++d) {
    double sum = A[c + q*d];
    for (std::size_t k = 0; k < d; ++k) sum -= A[c + q*k]*A[d + q*k];
    if (c > d) { A[c + q*d] = sum/A[d + q*d]; continue; }
    if (!(sum > 0. && std::isfinite(sum))) throw std::domain_error("Unresolved precision of a coefficient.");
    A[c + q*c] = std::sqrt(sum);
    answer += std::log(sum);
  }
  return answer;
}

// Solve with the lower factor in `Sweep::gain()` and `Sweep::run()`.
inline void forward(const std::vector<double>& L, std::size_t q, double* x) {
  for (std::size_t c = 0; c < q; ++c) {
    for (std::size_t d = 0; d < c; ++d) x[c] -= L[c + q*d]*x[d];
    x[c] /= L[c + q*c];
  }
}

// Solve with its transpose in `whiten()` and `Sweep::run()`.
inline void backward(const std::vector<double>& L, std::size_t q, double* x) {
  for (std::size_t c = q; c-- > 0;) {
    for (std::size_t d = c + 1; d < q; ++d) x[c] -= L[d + q*c]*x[d];
    x[c] /= L[c + q*c];
  }
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Coordinates of a shared g prior
//'
//' Maps the innovations of `prior_g()` to the active coefficients.
//'
//' @section Model and estimand of the active Gram factor:
//' Given active columns \eqn{S}, the centered coefficients `out` in units
//' of their scale must have precision \eqn{G_{SS}}. Inactive outputs are
//' zero. The input `z` on \eqn{S} is standard multivariate normal.
//'
//' @section Derivation:
//' 1. Use the map and Jacobian of `prior_g()` with the scale applied by
//'    the caller. The native lower factor \eqn{L} of \eqn{G_{SS}} is the
//'    transpose of its upper factor. Thus `backward` solves
//'    \eqn{L^\top x=z_S} and `color` multiplies by \eqn{L^\top}.
//' 2. Scatter into original order. Both maps use exact zeros as padding.
//'    An active continuous coordinate is nonzero almost surely.
//'
//' @section What must not change:
//' Restrict the precision before inversion. The padding convention is local
//' to this transform. `Sweep::run()` takes inclusion from the unit flags.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-shared-g.R`
//' @noRd
inline void whiten(const double* G, std::size_t K, const double* z, double* out) {
  std::vector<std::size_t> open;
  for (std::size_t j = 0; j < K; ++j) { out[j] = 0.; if (z[j] != 0.) open.push_back(j); }
  const std::size_t q = open.size();
  std::vector<double> L(q*q), x(q);
  for (std::size_t c = 0; c < q; ++c) {
    x[c] = z[open[c]];
    for (std::size_t d = 0; d < q; ++d) L[c + q*d] = G[open[c] + K*open[d]];
  }
  cholesky(L, q);
  backward(L, q, x.data());
  for (std::size_t c = 0; c < q; ++c) out[open[c]] = x[c];
}

// Inverse of `whiten()` on the same active set.
inline void color(const double* G, std::size_t K, const double* x, double* z) {
  std::vector<std::size_t> open;
  for (std::size_t j = 0; j < K; ++j) { z[j] = 0.; if (x[j] != 0.) open.push_back(j); }
  const std::size_t q = open.size();
  std::vector<double> L(q*q);
  for (std::size_t c = 0; c < q; ++c) for (std::size_t d = 0; d < q; ++d) L[c + q*d] = G[open[c] + K*open[d]];
  cholesky(L, q);
  for (std::size_t c = 0; c < q; ++c) for (std::size_t d = c; d < q; ++d) z[open[c]] += L[d + q*c]*x[open[d]];
}

// See `ScaleDensity::operator()` for the tridiagonal reduction.
class ScaleDensity {
  std::size_t q_;
  std::vector<double> diagonal_, off_, w_;

public:
  ScaleDensity(std::vector<double> K, std::vector<double> w, std::size_t q) : q_(q), diagonal_(q), off_(q, 0.), w_(std::move(w)) {
    std::vector<double> v(q), p(q);
    for (std::size_t c = 0; c + 2 < q; ++c) {
      double norm = 0.;
      for (std::size_t i = c + 1; i < q; ++i) norm += K[i + q*c]*K[i + q*c];
      norm = std::sqrt(norm);
      if (!(norm > 0.)) continue;
      const double first = K[c + 1 + q*c], alpha = first > 0. ? -norm : norm;
      double square = 0.;
      for (std::size_t i = c + 1; i < q; ++i) {
        v[i] = K[i + q*c] - (i == c + 1 ? alpha : 0.);
        square += v[i]*v[i];
      }
      const double tau = 2./square;
      double vp = 0., vw = 0.;
      for (std::size_t i = c + 1; i < q; ++i) {
        p[i] = 0.;
        for (std::size_t j = c + 1; j < q; ++j) p[i] += tau*K[i + q*j]*v[j];
        vp += v[i]*p[i];
        vw += v[i]*w_[i];
      }
      for (std::size_t i = c + 1; i < q; ++i) {
        p[i] -= .5*tau*vp*v[i];
        w_[i] -= tau*vw*v[i];
      }
      for (std::size_t i = c + 1; i < q; ++i) for (std::size_t j = c + 1; j < q; ++j) K[i + q*j] -= v[i]*p[j] + p[i]*v[j];
      K[c + 1 + q*c] = K[c + q*(c + 1)] = alpha;
    }
    for (std::size_t c = 0; c < q; ++c) {
      diagonal_[c] = K[c + q*c];
      if (c + 1 < q) off_[c] = K[c + 1 + q*c];
    }
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Integrated likelihood of a scale
  //'
  //' Evaluates the normal integral used by `Sweep::scale()`.
  //'
  //' @section Model and estimand of the scale likelihood:
  //' For \eqn{y\sim N_q(0,I)} and \eqn{s=\exp(t)} with `log_scale` \eqn{t},
  //' the likelihood relative to \eqn{s=0} is
  //' \deqn{M(s)=E_y\exp(s w^\top y-s^2 y^\top K y/2).}
  //'
  //' @section Derivation:
  //' 1. Complete the square at \eqn{sB^{-1}w}, \eqn{B=I+s^2K}. The normal
  //'    integral contributes \eqn{(2\pi)^{q/2}|B|^{-1/2}}, cancelling the
  //'    prior's power of \eqn{2\pi}. Hence
  //'    \deqn{\log M(s)=(s^2 w^\top B^{-1}w-\log|B|)/2.}
  //' 2. The constructor applies orthogonal reflections \eqn{Q=I-\tau vv^\top}
  //'    to both `K` and `w`. This preserves the integral and reduces `K`
  //'    to `diagonal_` and `off_`.
  //' 3. In the tridiagonal system let \eqn{b_i=B_{i,i-1}} (`off`).
  //'    Elimination gives `ratio` \eqn{b_i/d_{i-1}}, `pivot`
  //'    \eqn{d_i=B_{ii}-b_i^2/d_{i-1}} and `x`
  //'    \eqn{x_i=w_i-b_i x_{i-1}/d_{i-1}}, starting with zero ratio.
  //'    Sum \eqn{(s^2x_i^2/d_i-\log d_i)/2} over pivots.
  //'
  //' @section What must not change:
  //' Transform the score with the matrix. Retain every determinant term.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-normal-sweep.R`
  //' @noRd
  double operator()(double log_scale) const {
    const double square = std::exp(2.*log_scale);
    double answer = 0., pivot = 1., x = 0., off = 0.;
    for (std::size_t c = 0; c < q_; ++c) {
      const double ratio = off/pivot;
      x = w_[c] - ratio*x;
      pivot = 1. + square*diagonal_[c] - ratio*off;
      if (!(pivot > 0.)) return -kInf;
      off = square*off_[c];
      answer += .5*(square*x*x/pivot - std::log(pivot));
    }
    return std::isfinite(answer) ? answer : -kInf;
  }
};

// See `Rescaled::operator()` for the terms cached at the current SD.
class Rescaled {
  struct Heavy { double e, mean, scale, df; };   // df = 0 for a Laplace prior
  double square_ = 0., linear_ = 0., count_ = 0.;
  std::vector<Heavy> heavy_;

public:
  Rescaled(const Prior& prior, const State& s, const Quadratic& lik) {
    const std::size_t p = prior.columns.size();
    std::vector<double> D(p), df(p, -1.);
    for (std::size_t c = 0; c < p; ++c) D[c] = prior.columns[c].base;
    for (std::size_t k = 0; k < prior.scales.size(); ++k) for (std::size_t c : prior.scales[k].columns) {
      if (prior.scales[k].latent()) df[c] = prior.scales[k].df; else D[c] *= std::exp(s.log_scale[k]);
    }
    std::vector<std::size_t> open;
    for (std::size_t j = 0; j < prior.units.size(); ++j) if (s.open[j]) {
      for (std::size_t c : prior.units[j].columns) if (!prior.columns[c].raw) open.push_back(c);
    }
    for (std::size_t c : open) {
      const double e = lik.e[prior.columns[c].at], mean = prior.columns[c].mean;
      count_ += 1.;
      if (df[c] >= 0.) { heavy_.push_back({e, mean, D[c], df[c]}); continue; }
      linear_ += e*mean/(D[c]*D[c]);
      if (prior.gram.empty()) { square_ += e*e/(D[c]*D[c]); continue; }
      for (std::size_t d : open) square_ += e*lik.e[prior.columns[d].at]*prior.gram[c + p*d]/(D[c]*D[d]);
    }
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Coefficient density at fixed physical effects
  //'
  //' Supplies the coefficient term of the residual SD update.
  //'
  //' @section Model and estimand of the rescaling move:
  //' In `bt_gaussian_sampler()` hold physical coefficients \eqn{\beta},
  //' gates and explicit prior scales fixed. Change the residual SD from
  //' \eqn{\sigma} to \eqn{\sigma'} with `at` \eqn{t=\log(\sigma/\sigma')}.
  //' For the `count_` \eqn{d} open columns with priors in residual SD units,
  //' preserve their conditional prior density in physical units
  //' \deqn{p(\beta\mid\sigma')=(\sigma')^{-d}p_e(\beta/\sigma').}
  //'
  //' @section Derivation:
  //' 1. With `ratio` \eqn{r=e^t}, the proposed standardized vector is
  //'    \eqn{re} for \eqn{e=\beta/\sigma}. The Jacobian relative to the
  //'    starting point contributes \eqn{d\,t} to the log density.
  //' 2. On the normal block set \eqn{J=D^{-1}H D^{-1}} using only explicit
  //'    scales in `D`. Expanding \eqn{-(re-m)^\top J(re-m)/2} leaves
  //'    \eqn{r\,m^\top Je-r^2 e^\top Je/2} up to constants in `at`.
  //'    These products use `linear_` and `square_`. Nonzero means occur
  //'    only on independent axes.
  //' 3. For each `heavy_` entry integrate its latent variance as in
  //'    `Scale::log_density()`. For \eqn{z=(re_i-m_i)/D_i} add
  //'    \eqn{-(\nu+1)\log(1+z^2/\nu)/2} or \eqn{-\sqrt{2}|z|}.
  //'    The normalizers of `prior()` and \eqn{1/D_i} are constant here.
  //'
  //' @section What must not change:
  //' Count each open standardized column, including heavy tails. Closed
  //' columns and `raw` priors contribute no such factor. The caller adds
  //' the likelihood, SD prior and any separate budget terms.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-gaussian-sampler.R`
  //' * `maths/checks/normal-sweep.wl`
  //' @noRd
  double operator()(double at) const {
    const double ratio = std::exp(at);
    double answer = count_*at + ratio*(linear_ - .5*ratio*square_);
    for (const Heavy& x : heavy_) {
      const double z = (ratio*x.e - x.mean)/x.scale;
      answer -= x.df > 0. ? .5*(x.df + 1.)*std::log1p(z*z/x.df) : std::sqrt(2.)*std::abs(z);
    }
    return answer;
  }
};

// See `Sweep::run()` for the joint update and the role of Laws.
template<class Laws, class RNG>
class Sweep {
  const Prior& prior_;
  State& s_;
  Quadratic& lik_;
  Laws& laws_;
  RNG& rng_;
  const std::size_t p_, size_;
  std::vector<double> P_, r_, D_, mean_, T_, H_;
  std::vector<char> in_;

  // Gram entries and prior precision for `Sweep::run()`.
  double h(std::size_t i, std::size_t j) const { return prior_.gram.empty() ? (i == j ? 1. : 0.) : prior_.gram[i + p_*j]; }
  double precision(std::size_t i, std::size_t j) const {
    const double value = h(i, j);
    return value == 0. ? 0. : value/D_[i]/D_[j];
  }
  double& at(std::size_t i, std::size_t j) { return T_[i + size_*j]; }

  // Sweep or undo a column of the Schur complement in `Sweep::gain()`.
  static void pivot(std::vector<double>& M, std::size_t size, std::size_t k, bool out) {
    const double d = M[k + size*k];
    if (!(out ? d < 0. : d > 0.) || !std::isfinite(d)) throw std::domain_error("Unresolved precision of a coefficient.");
    for (std::size_t j = 0; j < size; ++j) if (j != k) {
      const double ratio = M[k + size*j]/d;
      if (ratio == 0.) continue;
      for (std::size_t i = 0; i < size; ++i) if (i != k) M[i + size*j] -= M[i + size*k]*ratio;
    }
    const double scale = out ? -1./d : 1./d;
    for (std::size_t i = 0; i < size; ++i) if (i != k) M[i + size*k] = M[k + size*i] = M[i + size*k]*scale;
    M[k + size*k] = -1./d;
  }
  // See `Sweep::gain()` for the swept score and precision.
  void toggle(std::size_t c) {
    pivot(T_, size_, c, in_[c]);
    in_[c] = !in_[c];
  }
  // Update both determinants in `Sweep::gain()`.
  void toggle_unit(std::size_t j) {
    for (std::size_t c : prior_.units[j].columns) {
      if (!H_.empty()) pivot(H_, p_, c, in_[c]);
      toggle(c);
    }
    s_.open[j] = !s_.open[j];
  }

  // See `Sweep::run()` and `Sweep::scale()` for the omitted prior.
  void assemble(const Scale* without) {
    T_.assign(size_*size_, 0.);
    std::fill(in_.begin(), in_.end(), 0);
    std::vector<char> skip(p_, 0);
    if (without) for (std::size_t c : without->columns) skip[c] = 1;
    for (std::size_t i = 0; i < p_; ++i) {
      double linear = r_[i];
      for (std::size_t j = 0; j < p_; ++j) {
        const double extra = skip[i] || skip[j] ? 0. : precision(i, j);
        at(i, j) = P_[i + p_*j] + extra;
        linear += extra*mean_[j];
      }
      at(i, p_) = at(p_, i) = linear;
    }
    for (std::size_t j = 0; j < prior_.units.size(); ++j) if (s_.open[j]) {
      for (std::size_t c : prior_.units[j].columns) if (!skip[c]) toggle(c);
    }
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Collapsed odds of a coefficient unit
  //'
  //' Computes the likelihood part of the gate update in `Sweep::run()`.
  //'
  //' @section Model and estimand of a gate:
  //' Given scales and other gates, compare opening all columns \eqn{C} of
  //' unit `j` with closing them at zero. Integrate every open coefficient,
  //' including the other open columns \eqn{S} in both models. With marginal
  //' likelihood \eqn{M}, the target log odds are
  //' \deqn{\mathrm{odds}+\log M(S\cup C)-\log M(S).}
  //' `Laws` supplies prior log odds, including any change in the budget law.
  //'
  //' @section Derivation:
  //' 1. Use posterior precision \eqn{A} and score \eqn{b} from `Sweep::run()`.
  //'    Completing the square for an open set \eqn{U} gives, up to common terms,
  //'    \deqn{2\log M(U)=\log|H_{UU}|-2\sum_{i\in U}\log D_i-\log|A_{UU}|+b_U^\top A_{UU}^{-1}b_U-m_U^\top J_U m_U.}
  //'    The Gaussian integral cancels the normal density's power of \eqn{2\pi}.
  //'    For flat columns omit their \eqn{\log D_i} and keep their common
  //'    integral factor \eqn{\sqrt{2\pi}} implicit in both models.
  //' 2. Sweeping \eqn{S} in `T_` leaves the Schur complement and score
  //'    \deqn{W=A_{CC}-A_{CS}A_{SS}^{-1}A_{SC},\qquad v=b_C-A_{CS}A_{SS}^{-1}b_S.}
  //'    Thus the determinant ratio is \eqn{|W|} and the quadratic increment
  //'    is \eqn{v^\top W^{-1}v}. Apply the same determinant rule to `H_`.
  //' 3. If already open, the stored block and score are \eqn{-W^{-1}}
  //'    and \eqn{W^{-1}v}. `sign` negates the block and its log determinant.
  //'    Either way `forward` gives a vector with the required squared norm.
  //'    Only independent columns have nonzero means, so subtract
  //'    \eqn{\sum_{i\in C}(m_i/D_i)^2} from the quadratic increment.
  //' 4. `gate` uses the inverse logit of `change` and toggles the whole unit.
  //'
  //' @section What must not change:
  //' Use the active Gram determinant even for a single proposed column.
  //' A fixed flat column stays in both integrals with the same prior constant.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-normal-sweep.R`
  //' * `tests/testthat/test-shared-g.R`
  //' * `maths/checks/normal-sweep.wl`
  //' @noRd
  double gain(std::size_t j) {
    const std::vector<std::size_t>& C = prior_.units[j].columns;
    const std::size_t q = C.size();
    const double sign = in_[C[0]] ? -1. : 1.;
    std::vector<double> W(q*q), v(q);
    const auto block = [&](const std::vector<double>& M, std::size_t size) {
      for (std::size_t a = 0; a < q; ++a) for (std::size_t b = 0; b < q; ++b) W[a + q*b] = sign*M[C[a] + size*C[b]];
      return sign*cholesky(W, q);
    };
    double answer = H_.empty() ? 0. : .5*block(H_, p_);
    answer -= .5*block(T_, size_);
    for (std::size_t a = 0; a < q; ++a) v[a] = at(C[a], p_);
    forward(W, q, v.data());
    for (std::size_t a = 0; a < q; ++a) {
      const double m = mean_[C[a]]/D_[C[a]];
      answer += .5*(v[a]*v[a] - m*m) - std::log(D_[C[a]]);
    }
    return answer;
  }

  // Bernoulli update with the log odds in `Sweep::gain()`.
  void gate(std::size_t j) {
    if (!prior_.units[j].gated) return;
    const double odds = laws_.odds(j, s_.open), change = odds + gain(j);
    const bool open = odds == kInf || (odds > -kInf && std::log(rng_.uniform()) < -std::log1p(std::exp(-change)));
    if (open != static_cast<bool>(s_.open[j])) toggle_unit(j);
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Exchange of two inclusion units
  //'
  //' Proposes a direct transition between models of equal gate count.
  //'
  //' @section Model and estimand of an exchange:
  //' Given the scales and remaining units \eqn{S}, preserve the collapsed
  //' posterior of `Sweep::gain()`. Replace open unit `a` with closed unit
  //' `b`. Write \eqn{\pi_j} for the joint prior weight and \eqn{M_j}
  //' for the integrated likelihood with \eqn{j} added to \eqn{S}.
  //'
  //' @section Derivation:
  //' 1. With \eqn{o} open and \eqn{c} closed gated units, each proposal
  //'    has probability \eqn{1/(oc)} in either direction.
  //' 2. `exchange` supplies the log prior ratio of the two endpoints.
  //'    Subtract the gain of `a`, remove it and add the gain of `b`.
  //'    The common baseline likelihood cancels, giving
  //'    \deqn{\mathrm{change}=\log(\pi_b/\pi_a)+\log(M_b/M_a).}
  //' 3. Open `b` with probability \eqn{\min(1,\exp(\mathrm{change}))}.
  //'    On rejection reopen `a`.
  //'
  //' @section What must not change:
  //' The intermediate state can have zero prior mass. Never divide by it.
  //' Unit sizes in columns need not match.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-gaussian-sampler.R`
  //' @noRd
  void swap() {
    std::vector<std::size_t> open, closed;
    for (std::size_t j = 0; j < prior_.units.size(); ++j) if (prior_.units[j].gated) (s_.open[j] ? open : closed).push_back(j);
    if (open.empty() || closed.empty()) return;
    const auto pick = [&](const std::vector<std::size_t>& x) {
      return x[std::min(x.size() - 1, static_cast<std::size_t>(rng_.uniform()*x.size()))];
    };
    const std::size_t a = pick(open), b = pick(closed);
    // The state between the two may have probability zero.
    double change = laws_.exchange(a, b, s_.open);
    if (change == -kInf) return;
    change -= gain(a);
    toggle_unit(a);
    change += gain(b);
    toggle_unit(std::log(rng_.uniform()) < change ? b : a);
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Conditional density of a log scale
  //'
  //' Updates one multiplier of the prior scales in `Sweep::run()`.
  //'
  //' @section Model and estimand of a log scale:
  //' Given gates and other scales, integrate all open coefficients. For
  //' \eqn{t=\log s} preserve the density proportional to \eqn{p_t(t)M(s)}.
  //' Here \eqn{M} is the marginal likelihood and `prior` supplies the
  //' conditional prior in log SD units, including any budget dependence.
  //'
  //' @section Derivation:
  //' 1. For a node \eqn{x>0} with \eqn{s=x^a}, `Laws` uses
  //'    \eqn{p_t(t)=p_x(e^{t/a})e^{t/a}/|a|} up to constants. Latent
  //'    scales use `Scale::log_density()`. With no open columns affected,
  //'    the likelihood is constant and the update uses the prior kernel.
  //' 2. Unsweep the affected open columns `open`. Other open coefficients
  //'    remain integrated out. Removing the old prior leaves likelihood
  //'    score \eqn{b} and curvature \eqn{F}. For their Gram block
  //'    \eqn{H=LL^\top}, set \eqn{B=\mathrm{diag}(D_i/\mathrm{unit})}
  //'    with `unit` the old scale. Write
  //'    \deqn{e=m+s B L^{-\top}y,\qquad y\sim N(0,I).}
  //'    For \eqn{q} affected open columns the Jacobian \eqn{s^q|B|/|L|}
  //'    cancels the square root of the prior precision determinant.
  //' 3. Substitution gives `ScaleDensity::operator()` the arguments
  //'    \deqn{w=L^{-1}B(b-Fm),\qquad K=L^{-1}BFB L^{-\top}.}
  //'    Subtracting the stored curvature times the mean cancels the old
  //'    prior score exactly in algebra. `rebuild` omits the prior at assembly
  //'    when subtraction could erase the likelihood.
  //' 4. Slice `density` on the log scale. Replace the old precision and
  //'    score for all affected columns, then sweep the open ones again.
  //'
  //' @section What must not change:
  //' A scale affecting a correlated block acts on the whole block.
  //' Update closed columns too so a later gate sees the new scale.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-normal-sweep.R`
  //' * `tests/testthat/test-r2-sampler.R`
  //' @noRd
  void scale(std::size_t k) {
    const Scale& own = prior_.scales[k];
    std::vector<std::size_t> open;
    std::vector<double> held;
    for (std::size_t j = 0; j < prior_.units.size(); ++j) if (s_.open[j]) {
      for (std::size_t c : prior_.units[j].columns) {
        if (std::find(own.columns.begin(), own.columns.end(), c) != own.columns.end()) open.push_back(c);
      }
    }
    const std::size_t q = open.size();
    const double before = s_.log_scale[k], unit = std::exp(before);
    double next = before;
    // A prior that dominates the likelihood is not subtracted from the
    // matrix, which would lose the likelihood.
    bool rebuild = false;
    for (std::size_t c : own.columns) if (precision(c, c) > 1e6*P_[c + p_*c]) rebuild = true;
    if (!q) {
      next = own.latent() ? own.draw(rng_) : laws_.draw(k, s_.open);
    } else {
      std::function<double(double)> prior;
      if (own.latent()) prior = [&own](double value) { return own.log_density(value); }; else prior = laws_.prior(k, s_.open);
      // The likelihood of these columns with the others integrated out
      if (rebuild) assemble(&own); else for (std::size_t c : open) toggle(c);
      std::vector<double> K(q*q), L(q*q), w(q);
      for (std::size_t a = 0; a < q; ++a) for (std::size_t b = 0; b < q; ++b) {
        const std::size_t i = open[a], j = open[b];
        K[a + q*b] = at(i, j) - (rebuild ? 0. : precision(i, j));
        L[a + q*b] = h(i, j);
      }
      for (std::size_t a = 0; a < q; ++a) {
        w[a] = at(open[a], p_);
        for (std::size_t b = 0; b < q; ++b) w[a] -= at(open[a], open[b])*mean_[open[b]];
        w[a] *= D_[open[a]]/unit;
      }
      for (std::size_t a = 0; a < q; ++a) for (std::size_t b = 0; b < q; ++b) K[a + q*b] *= D_[open[a]]/unit*(D_[open[b]]/unit);
      if (!prior_.gram.empty()) {
        cholesky(L, q);
        forward(L, q, w.data());
        for (std::size_t b = 0; b < q; ++b) forward(L, q, &K[q*b]);
        for (std::size_t a = 0; a < q; ++a) for (std::size_t b = 0; b < a; ++b) std::swap(K[a + q*b], K[b + q*a]);
        for (std::size_t b = 0; b < q; ++b) forward(L, q, &K[q*b]);
      }
      const ScaleDensity likelihood(std::move(K), std::move(w), q);
      const auto density = [&](double value) {
        const double answer = prior(value);
        return answer == -kInf ? answer : answer + likelihood(value);
      };
      for (int i = 0; i < 3; ++i) next = budget::slice(density, next, 1.5, rng_);
    }
    s_.log_scale[k] = next;
    if (!own.latent()) laws_.moved(k, next - before);
    const std::vector<std::size_t>& all = own.columns;
    if (rebuild) {
      for (std::size_t c : all) D_[c] *= std::exp(next - before);
      assemble(nullptr);
    } else {
      for (int sign = -1; sign <= 1; sign += 2) {
        for (std::size_t i : all) {
          double linear = 0.;
          for (std::size_t j : all) {
            const double value = sign*precision(i, j);
            at(i, j) += value;
            linear += value*mean_[j];
          }
          at(i, p_) += linear;
          at(p_, i) += linear;
        }
        if (sign < 0) for (std::size_t c : all) D_[c] *= std::exp(next - before);
      }
      for (std::size_t c : open) toggle(c);
    }
    for (std::size_t c : all) if (!(D_[c] > 0. && std::isfinite(D_[c]) && std::isfinite(1./(D_[c]*D_[c])))) {
      throw std::domain_error("A prior scale is not representable.");
    }
  }

  // Restore the joint conditional coefficients in `Sweep::run()`.
  void draw() {
    std::vector<std::size_t> open;
    for (std::size_t j = 0; j < prior_.units.size(); ++j) if (s_.open[j]) {
      open.insert(open.end(), prior_.units[j].columns.begin(), prior_.units[j].columns.end());
    }
    const std::size_t q = open.size();
    std::vector<double> A(q*q), x(q);
    for (std::size_t a = 0; a < q; ++a) {
      x[a] = r_[open[a]];
      for (std::size_t b = 0; b < q; ++b) {
        const double extra = precision(open[a], open[b]);
        A[a + q*b] = P_[open[a] + p_*open[b]] + extra;
        x[a] += extra*mean_[open[b]];
      }
    }
    cholesky(A, q);
    forward(A, q, x.data());
    for (double& value : x) value += rng_.normal();
    backward(A, q, x.data());
    for (const Column& column : prior_.columns) lik_.e[column.at] = 0.;
    for (std::size_t a = 0; a < q; ++a) lik_.e[prior_.columns[open[a]].at] = x[a];
    std::vector<double> unit(p_, 1.);
    for (std::size_t k = 0; k < prior_.scales.size(); ++k) if (prior_.scales[k].latent()) {
      unit[prior_.scales[k].columns[0]] = std::exp(s_.log_scale[k]);
    }
    for (std::size_t c = 0; c < p_; ++c) s_.latent[c] = unit[c]*rng_.normal();
    for (std::size_t c : open) s_.latent[c] = (lik_.e[prior_.columns[c].at] - mean_[c])/D_[c]*unit[c];
  }

public:
  // Set up the quadratic and auxiliary scales in `Sweep::run()`.
  Sweep(const Prior& prior, State& s, Quadratic& lik, double sd, Laws& laws, RNG& rng)
      : prior_(prior), s_(s), lik_(lik), laws_(laws), rng_(rng), p_(prior.columns.size()), size_(p_ + 1),
        P_(p_*p_), r_(p_), D_(p_), mean_(p_), in_(p_, 0) {
    std::vector<char> own(lik.p, 0);
    for (const Column& column : prior.columns) own[column.at] = 1;
    for (std::size_t i = 0; i < p_; ++i) {
      const Column& column = prior.columns[i];
      const double unit = column.raw ? 1./sd : 1.;
      D_[i] = column.base*unit;
      mean_[i] = column.mean*unit;
      r_[i] = lik.g[column.at];
      for (std::size_t j = 0; j < lik.p; ++j) if (!own[j]) r_[i] -= lik.P[column.at + lik.p*j]*lik.e[j];
      for (std::size_t j = 0; j < p_; ++j) P_[i + p_*j] = lik.P[column.at + lik.p*prior.columns[j].at];
    }
    // The latent scales given the current coefficients
    for (std::size_t k = 0; k < prior.scales.size(); ++k) {
      const Scale& own_scale = prior.scales[k];
      if (own_scale.latent()) s.log_scale[k] = own_scale.draw(s.latent[own_scale.columns[0]], rng);
      for (std::size_t c : own_scale.columns) D_[c] *= std::exp(s.log_scale[k]);
    }
    if (!prior.gram.empty()) {
      H_ = prior.gram;
      for (std::size_t j = 0; j < prior.units.size(); ++j) if (s.open[j]) {
        for (std::size_t c : prior.units[j].columns) pivot(H_, p_, c, false);
      }
    }
    assemble(nullptr);
  }

  // Diagonal multipliers D in `Sweep::run()`, before Gram adjustment.
  const std::vector<double>& prior_sd() const { return D_; }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Joint sweep of conditionally normal coefficients
  //'
  //' Updates the normal block of `bt_gaussian_sampler()`.
  //'
  //' @section Model and estimand of the coefficient sweep:
  //' Condition on the reduced Gaussian likelihood, residual SD \eqn{\sigma}
  //' and all other coefficients. Let \eqn{e=\beta/\sigma} and \eqn{S} index
  //' the open columns of this block. Closed entries are zero. Given flags
  //' \eqn{\gamma} and log scales \eqn{t} (including auxiliary scales), let
  //' \eqn{m} be `mean_` and \eqn{D} the diagonal matrix with entries `D_`.
  //' With `gram` \eqn{H} or the identity, the active prior precision is
  //' \eqn{J_S=D_S^{-1}H_{SS}D_S^{-1}}. Preserve the joint posterior
  //' \deqn{p(\gamma,t,e_S\mid\cdot)\propto p(\gamma,t)\exp(r_S^\top e_S-e_S^\top P_{SS}e_S/2)\,N(e_S;m_S,J_S^{-1}).}
  //' `Laws` and `Scale::log_density()` give the joint prior through conditional
  //' ratios. Apply the normal density only to proper coordinates. An always
  //' open flat coordinate has constant density and zero precision as in
  //' `prior_jeffreys()`.
  //'
  //' @section Derivation:
  //' 1. For owned columns \eqn{I} and outside columns \eqn{O}, the constructor
  //'    takes `P_` from the owned block and `r_` from \eqn{g_I-P_{IO}e_O}.
  //'    Divide `raw` locations and scales by \eqn{\sigma}, absorbing the
  //'    Jacobian \eqn{\sigma} per raw density. Multiply each base scale by
  //'    its factors \eqn{\exp(t_k)}. Refresh latent scales given the old slabs.
  //' 2. Multiplying the normal kernels gives precision and score
  //'    \deqn{A_{SS}=P_{SS}+J_S,\qquad b_S=r_S+J_S m_S.}
  //'    `assemble` augments the full precision by the score in `T_`.
  //'    `Sweep::gain()`, `Sweep::swap()` and `Sweep::scale()` update flags
  //'    and scales after integrating the coefficients.
  //' 3. For \eqn{A_{SS}=LL^\top}, `draw` solves
  //'    \eqn{e_S=L^{-\top}(L^{-1}b_S+z)}, \eqn{z\sim N(0,I)}.
  //'    This has mean \eqn{A_{SS}^{-1}b_S} and covariance \eqn{A_{SS}^{-1}}.
  //'    Refresh closed auxiliary coordinates from their conditional priors.
  //'
  //' @section What must not change:
  //' Reverse the order of the reversible marginal moves for `reversed`.
  //' Always restore coefficients after the marginal moves.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-normal-sweep.R`
  //' * `tests/testthat/test-jeffreys.R`
  //' @noRd
  void run(bool reversed) {
    const std::size_t units = prior_.units.size(), scales = prior_.scales.size(), gates = prior_.gated();
    const std::size_t swaps = gates < 2 ? 0 : 1 + gates/4;
    const auto exchange = [&] { for (std::size_t i = 0; i < swaps; ++i) swap(); };
    if (reversed) {
      for (std::size_t k = scales; k-- > 0;) scale(k);
      exchange();
      for (std::size_t j = units; j-- > 0;) gate(j);
    } else {
      for (std::size_t j = 0; j < units; ++j) gate(j);
      exchange();
      for (std::size_t k = 0; k < scales; ++k) scale(k);
    }
    draw();
  }
};

} // namespace normal
} // namespace bt
#endif
