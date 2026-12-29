#ifndef BAYESTOOLS_NORMAL_SWEEP_H
#define BAYESTOOLS_NORMAL_SWEEP_H

#include "budget_sweep.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <vector>

// Coefficients with normal priors given positive scales, in the Gaussian
// likelihood exp(e'g - e'P e/2) of the standardized coefficients e = beta/sd.
// Column c has the prior SD D_c, the product of a constant and its scales,
// and the open columns S have the prior precision D_S^-1 H_SS D_S^-1. H is
// the identity, or a Gram matrix within a block that shares its scales.
//
// Inclusion gates and scales are updated with all these coefficients
// integrated out, and the coefficients are then drawn jointly. For the
// posterior precision A = P + D^-1 H D^-1 of all columns, a symmetric matrix
// in which the open columns are swept holds the integrated likelihood ratio
// of every gate and every scale.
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

// A multiplier of the prior SD of its columns. A latent scale of one column
// exists during an update only. Its square is inverse gamma (df/2, df/2) for
// a t prior, and exponential with mean one for a Laplace prior.
struct Scale {
  std::vector<std::size_t> columns;
  double df = 0.;
  bool laplace = false;
  bool latent() const { return laplace || df > 0.; }
  // log density of the logarithm of a latent scale
  double log_density(double at) const {
    return laplace ? 2.*at - std::exp(2.*at) : -df*at - .5*df*std::exp(-2.*at);
  }
  template<class RNG>
  double draw(RNG& rng) const {
    return laplace ? .5*std::log(rng.exponential()) : -.5*(budget::log_gamma_draw(.5*df, rng) - std::log(.5*df));
  }
  // Given the coefficient 'z' in units of its other scales. For a Laplace
  // prior the inverse square is inverse Gaussian with mean sqrt(2)/|z| and
  // shape 2, and its two roots (Michael, Schucany and Haas, 1976) stay
  // finite at zero.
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

// Lower Cholesky factor in place, by column. Returns the log determinant.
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

inline void forward(const std::vector<double>& L, std::size_t q, double* x) {
  for (std::size_t c = 0; c < q; ++c) {
    for (std::size_t d = 0; d < c; ++d) x[c] -= L[c + q*d]*x[d];
    x[c] /= L[c + q*c];
  }
}

inline void backward(const std::vector<double>& L, std::size_t q, double* x) {
  for (std::size_t c = q; c-- > 0;) {
    for (std::size_t d = c + 1; d < q; ++d) x[c] -= L[d + q*c]*x[d];
    x[c] /= L[c + q*c];
  }
}

// Coefficients with the prior precision G_SS on the coordinates S where z is
// not zero, for independent standard normal z_S.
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

// The coordinates z of coefficients x that are zero outside of S.
inline void color(const double* G, std::size_t K, const double* x, double* z) {
  std::vector<std::size_t> open;
  for (std::size_t j = 0; j < K; ++j) { z[j] = 0.; if (x[j] != 0.) open.push_back(j); }
  const std::size_t q = open.size();
  std::vector<double> L(q*q);
  for (std::size_t c = 0; c < q; ++c) for (std::size_t d = 0; d < q; ++d) L[c + q*d] = G[open[c] + K*open[d]];
  cholesky(L, q);
  for (std::size_t c = 0; c < q; ++c) for (std::size_t d = c; d < q; ++d) z[open[c]] += L[d + q*c]*x[open[d]];
}

// log density of w and K in s for y ~ N(0, I) and exp(s y'w - s^2 y'K y/2):
//   -log|I + s^2 K|/2 + s^2 w'(I + s^2 K)^-1 w/2.
// An orthogonal reduction to a tridiagonal K makes an evaluation linear in
// the number of columns.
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

// Prior density of the open standardized coefficients of 'raw = false'
// columns when all are multiplied by exp(at), given the scales that are
// nodes and with the latent ones integrated out. Up to a constant.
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

// 'Laws' supplies
//   odds(j, open)    prior log odds of the gate of unit j given the others
//   exchange(a, b, open)  log prior ratio of opening b in place of a
//   prior(k, open)   log prior density of the logarithm of scale k, as a function
//   draw(k, open)    a logarithm of scale k from its prior
//   moved(k, change) a notice that this logarithm has changed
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

  double h(std::size_t i, std::size_t j) const { return prior_.gram.empty() ? (i == j ? 1. : 0.) : prior_.gram[i + p_*j]; }
  double precision(std::size_t i, std::size_t j) const {
    const double value = h(i, j);
    return value == 0. ? 0. : value/D_[i]/D_[j];
  }
  double& at(std::size_t i, std::size_t j) { return T_[i + size_*j]; }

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
  void toggle(std::size_t c) {
    pivot(T_, size_, c, in_[c]);
    in_[c] = !in_[c];
  }
  void toggle_unit(std::size_t j) {
    for (std::size_t c : prior_.units[j].columns) {
      if (!H_.empty()) pivot(H_, p_, c, in_[c]);
      toggle(c);
    }
    s_.open[j] = !s_.open[j];
  }

  // The swept matrix, optionally without the prior of the columns of one
  // scale, which are then not swept.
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

  // log ratio of the integrated likelihoods with unit j open and closed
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

  void gate(std::size_t j) {
    if (!prior_.units[j].gated) return;
    const double odds = laws_.odds(j, s_.open), change = odds + gain(j);
    const bool open = odds == kInf || (odds > -kInf && std::log(rng_.uniform()) < -std::log1p(std::exp(-change)));
    if (open != static_cast<bool>(s_.open[j])) toggle_unit(j);
  }

  // Exchange an open and a closed unit. Every pair has the same probability
  // before and after the exchange.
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

  // Prior SD of the standardized coefficient of every column
  const std::vector<double>& prior_sd() const { return D_; }

  // Every step leaves the posterior invariant and is its own time reversal,
  // so 'reversed' runs the time reversal of the whole update.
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
