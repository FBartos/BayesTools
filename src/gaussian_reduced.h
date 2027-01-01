#ifndef BAYESTOOLS_GAUSSIAN_REDUCED_H
#define BAYESTOOLS_GAUSSIAN_REDUCED_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

// Exact reduction of a Gaussian linear mixed model. With whitened rows
//   y = X beta + sd * (sum_b Z_b u_b + e),  e ~ N(0, I),
//   u_b[group,] = A_b z_b[group,],          z ~ N(0, I),
// write X = Q R and y0 = y - Q Q'y. The observations enter only through
//   gamma = R beta - Q'y,  |y0|^2,  T = Z'(y0, Q)  and  S = Z'Z.
// With M = I + A'SA = L L' and (h0, H) = L^-1 A'T, integration of every z
// leaves the quadratic
//   { |y0|^2 - |h0|^2 + 2 gamma'H'h0 + gamma'(I - H'H) gamma } / sd^2
// and the determinant 2 n log(sd) + log|M|. The loadings A are in units of
// the residual SD, which therefore never enters a factorization. S is
// sparse in blocks of one group of one term. The elimination order is
// fixed when the data are read.
//
// A plan with row weights has the same form for the likelihood
//   exp(sum_i k_i x_i - w_i x_i^2 / 2),  x = offset + X beta + sum_b Z_b u_b,
// with gamma = beta, G = X'WX in the place of the identity and the linear
// term c = X'(k - W offset). The weights change during sampling.
namespace bt {
namespace reduced {

constexpr double kVersion = 1.0;
constexpr double kWeighted = 2.0;
constexpr std::size_t kHeader = 12;

// A read-only view of the numeric plan. It travels as one JAGS constant.
struct Plan {
  std::size_t n, r, p, K, nodes, terms, loads, blocks, cells;
  double rss, log_weight;
  const double *R, *qy, *T, *size, *term, *start, *axes, *copies, *load, *Lp, *Li, *Lx, *S, *origin;
  const double *G = nullptr, *c = nullptr;   // packed, for a weighted plan

  static std::size_t length(const double* v) {
    const std::size_t r = at(v, 2), p = at(v, 3), K = at(v, 4), N = at(v, 5), B = at(v, 6),
                      E = at(v, 8);
    return kHeader + r*p + r + K*(r + 1) + 2*N + (N + 1) + 2*B + (B + 1) + (N + 1) + E + (E + 1) +
           at(v, 9) + K + (v[0] == kWeighted ? r*(r + 1)/2 + r : 0);
  }

  static std::size_t at(const double* v, std::size_t i) {
    if (!(v[i] >= 0.0 && v[i] <= 1e15 && v[i] == std::floor(v[i])))
      throw std::domain_error("Invalid Gaussian reduction.");
    return static_cast<std::size_t>(v[i]);
  }

  Plan(const double* v, std::size_t available) {
    if (available < kHeader || !(v[0] == kVersion || v[0] == kWeighted) || length(v) != available)
      throw std::domain_error("Invalid Gaussian reduction.");
    n = at(v, 1); r = at(v, 2); p = at(v, 3); K = at(v, 4); nodes = at(v, 5); terms = at(v, 6);
    loads = at(v, 7); blocks = at(v, 8); cells = at(v, 9);
    rss = v[10]; log_weight = v[11];
    const double* x = v + kHeader;
    auto take = [&](std::size_t count) { const double* y = x; x += count; return y; };
    R = take(r*p); qy = take(r); T = take(K*(r + 1)); size = take(nodes); term = take(nodes);
    start = take(nodes + 1); axes = take(terms); copies = take(terms); load = take(terms + 1); Lp = take(nodes + 1);
    Li = take(blocks); Lx = take(blocks + 1); S = take(cells); origin = take(K);
    if (v[0] == kWeighted) { G = take(r*(r + 1)/2); c = take(r); }
  }

  std::size_t output() const { return r*(r + 1)/2 + r + 2; }
};

inline std::size_t idx(const double* x, std::size_t i) { return static_cast<std::size_t>(x[i]); }

// The stacked lower triangle 'f' of one term as a square matrix of zeros
// See `reduce()` and `bt_gaussian()` for the repeated group blocks.
inline void expand_loadings(const double* f, std::size_t axes, std::size_t copies, double* A) {
  for (std::size_t j = 0; j < axes; j += copies) for (std::size_t i = j; i < axes; i += copies, ++f) {
    for (std::size_t g = 0; g < copies; ++g) A[i + g + axes*(j + g)] = *f;
  }
}

struct Work {
  std::vector<double> A, L, rhs;
  std::vector<std::size_t> head, next, at, position;
  double logdet = 0.0;
};

// Lower-triangular loadings of each term. A term with several copies has the
// effects of all groups as its axes, those of its first coefficient first: the
// loadings of the coefficients hold for every group.
// See `reduce()` for the factor in each term.
inline void unpack_loadings(const Plan& d, const double* loadings, Work& w) {
  std::size_t total = 0;
  for (std::size_t b = 0; b < d.terms; ++b) total += idx(d.axes, b)*idx(d.axes, b);
  w.A.assign(total, 0.0);
  double* A = w.A.data();
  for (std::size_t b = 0; b < d.terms; ++b) {
    expand_loadings(loadings + idx(d.load, b), idx(d.axes, b), idx(d.copies, b), A);
    A += idx(d.axes, b)*idx(d.axes, b);
  }
}

// Left-looking block Cholesky of I + A'SA in the fixed order.
// See `reduce()` for the precision blocks and log determinant.
inline bool factorize(const Plan& d, Work& w) {
  constexpr std::size_t none = std::numeric_limits<std::size_t>::max();
  std::vector<const double*> A(d.terms);
  std::size_t shift = 0;
  for (std::size_t b = 0; b < d.terms; ++b) {
    A[b] = w.A.data() + shift;
    shift += idx(d.axes, b)*idx(d.axes, b);
  }
  w.L.resize(d.cells);
  w.head.assign(d.nodes, none);
  w.next.assign(d.nodes, none);
  w.at.assign(d.nodes, 0);
  w.position.assign(d.nodes, 0);
  w.logdet = 0.0;
  std::vector<double> tmp;
  for (std::size_t J = 0; J < d.nodes; ++J) {
    const std::size_t qj = idx(d.size, J), first = idx(d.Lp, J), last = idx(d.Lp, J + 1);
    const double* Aj = A[idx(d.term, J)];
    for (std::size_t e = first; e < last; ++e) {
      const std::size_t I = idx(d.Li, e), qi = idx(d.size, I), x = idx(d.Lx, e);
      const double *Ai = A[idx(d.term, I)], *S = d.S + x;
      double* V = w.L.data() + x;
      w.position[I] = x;
      if (qi == 1 && qj == 1) {
        V[0] = Ai[0]*S[0]*Aj[0];
      } else {
        // V = Ai' (S Aj), both loadings lower triangular
        tmp.assign(qi*qj, 0.0);
        for (std::size_t j = 0; j < qj; ++j) for (std::size_t k = j; k < qj; ++k) {
          const double a = Aj[k + qj*j];
          if (a != 0.0) for (std::size_t i = 0; i < qi; ++i) tmp[i + qi*j] += S[i + qi*k]*a;
        }
        const std::size_t step = idx(d.copies, idx(d.term, I));
        for (std::size_t j = 0; j < qj; ++j) for (std::size_t i = 0; i < qi; ++i) {
          double sum = 0.0;
          for (std::size_t k = i; k < qi; k += step) sum += Ai[k + qi*i]*tmp[k + qi*j];
          V[i + qi*j] = sum;
        }
      }
      if (I == J) for (std::size_t i = 0; i < qj; ++i) V[i*(qj + 1)] += 1.0;
    }
    for (std::size_t k = w.head[J]; k != none;) {
      const std::size_t following = w.next[k], own = w.at[k], stop = idx(d.Lp, k + 1), qk = idx(d.size, k);
      const double* Lj = w.L.data() + idx(d.Lx, own);
      for (std::size_t f = own; f < stop; ++f) {
        const std::size_t I = idx(d.Li, f), qi = idx(d.size, I);
        const double* Li = w.L.data() + idx(d.Lx, f);
        double* V = w.L.data() + w.position[I];
        if (qi == 1 && qj == 1 && qk == 1) { V[0] -= Li[0]*Lj[0]; continue; }
        for (std::size_t j = 0; j < qj; ++j) for (std::size_t h = 0; h < qk; ++h) {
          const double a = Lj[j + qj*h];
          if (a != 0.0) for (std::size_t i = 0; i < qi; ++i) V[i + qi*j] -= Li[i + qi*h]*a;
        }
      }
      if (own + 1 < stop) {
        const std::size_t row = idx(d.Li, own + 1);
        w.at[k] = own + 1;
        w.next[k] = w.head[row];
        w.head[row] = k;
      }
      k = following;
    }
    double* D = w.L.data() + idx(d.Lx, first);
    for (std::size_t j = 0; j < qj; ++j) {
      for (std::size_t k = 0; k < j; ++k) {
        const double a = D[j + qj*k];
        for (std::size_t i = j; i < qj; ++i) D[i + qj*j] -= D[i + qj*k]*a;
      }
      const double pivot = D[j + qj*j];
      if (!(pivot > 0.0) || !std::isfinite(pivot)) return false;
      const double root = std::sqrt(pivot);
      w.logdet += std::log(pivot);
      for (std::size_t i = j; i < qj; ++i) D[i + qj*j] /= root;
    }
    for (std::size_t e = first + 1; e < last; ++e) {
      const std::size_t qi = idx(d.size, idx(d.Li, e));
      double* V = w.L.data() + idx(d.Lx, e);
      for (std::size_t j = 0; j < qj; ++j) {
        for (std::size_t k = 0; k < j; ++k) {
          const double a = D[j + qj*k];
          for (std::size_t i = 0; i < qi; ++i) V[i + qi*j] -= V[i + qi*k]*a;
        }
        for (std::size_t i = 0; i < qi; ++i) V[i + qi*j] /= D[j + qj*j];
      }
    }
    if (first + 1 < last) {
      const std::size_t row = idx(d.Li, first + 1);
      w.at[J] = first + 1;
      w.next[J] = w.head[row];
      w.head[row] = J;
    }
  }
  return std::isfinite(w.logdet);
}

// rhs = A' M for 'columns' right-hand sides stored by rows.
// See `reduce()` for the projection by the transposed loadings.
inline void project_loadings(const Plan& d, const double* M, std::size_t columns, Work& w) {
  w.rhs.assign(d.K*columns, 0.0);
  std::vector<const double*> A(d.terms);
  std::size_t shift = 0;
  for (std::size_t b = 0; b < d.terms; ++b) {
    A[b] = w.A.data() + shift;
    shift += idx(d.axes, b)*idx(d.axes, b);
  }
  for (std::size_t J = 0; J < d.nodes; ++J) {
    const std::size_t q = idx(d.size, J), s = idx(d.start, J);
    const double* a = A[idx(d.term, J)];
    for (std::size_t j = 0; j < q; ++j) for (std::size_t i = j; i < q; ++i) {
      const double f = a[i + q*j];
      if (f == 0.0) continue;
      double* out = w.rhs.data() + (s + j)*columns;
      const double* in = M + (s + i)*columns;
      for (std::size_t c = 0; c < columns; ++c) out[c] += f*in[c];
    }
  }
}

// See `reduce()` and `bt_gaussian_effects()` for the forward solve.
inline void solve_forward(const Plan& d, std::size_t columns, Work& w) {
  for (std::size_t J = 0; J < d.nodes; ++J) {
    const std::size_t q = idx(d.size, J), first = idx(d.Lp, J), last = idx(d.Lp, J + 1);
    double* own = w.rhs.data() + idx(d.start, J)*columns;
    const double* D = w.L.data() + idx(d.Lx, first);
    for (std::size_t j = 0; j < q; ++j) {
      for (std::size_t k = 0; k < j; ++k) {
        const double a = D[j + q*k];
        for (std::size_t c = 0; c < columns; ++c) own[j*columns + c] -= a*own[k*columns + c];
      }
      const double inverse = 1.0/D[j + q*j];
      for (std::size_t c = 0; c < columns; ++c) own[j*columns + c] *= inverse;
    }
    for (std::size_t e = first + 1; e < last; ++e) {
      const std::size_t I = idx(d.Li, e), qi = idx(d.size, I);
      const double* V = w.L.data() + idx(d.Lx, e);
      double* out = w.rhs.data() + idx(d.start, I)*columns;
      for (std::size_t k = 0; k < q; ++k) for (std::size_t i = 0; i < qi; ++i) {
        const double a = V[i + qi*k];
        if (a != 0.0) for (std::size_t c = 0; c < columns; ++c) out[i*columns + c] -= a*own[k*columns + c];
      }
    }
  }
}

// One right-hand side, in place.
// See `bt_gaussian_effects()` for the transposed solve.
inline void solve_backward(const Plan& d, Work& w) {
  for (std::size_t J = d.nodes; J-- > 0;) {
    const std::size_t q = idx(d.size, J), first = idx(d.Lp, J), last = idx(d.Lp, J + 1);
    double* own = w.rhs.data() + idx(d.start, J);
    for (std::size_t e = first + 1; e < last; ++e) {
      const std::size_t I = idx(d.Li, e), qi = idx(d.size, I);
      const double *V = w.L.data() + idx(d.Lx, e), *in = w.rhs.data() + idx(d.start, I);
      for (std::size_t k = 0; k < q; ++k) for (std::size_t i = 0; i < qi; ++i) own[k] -= V[i + qi*k]*in[i];
    }
    const double* D = w.L.data() + idx(d.Lx, first);
    for (std::size_t j = q; j-- > 0;) {
      for (std::size_t i = j + 1; i < q; ++i) own[j] -= D[i + q*j]*own[i];
      own[j] /= D[j + q*j];
    }
  }
}

// Packed precision of gamma (lower triangle by rows), linear term, constant
// and log determinant, for a unit residual SD. Loadings that no longer
// have a representable factorization give an infinite constant.
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Integration of the Gaussian group effects
//'
//' Builds the state used by `bt_gaussian_loglik()`, `quadratic()` and the
//' JAGS reduction node. The same algebra applies to `bt_latent_gaussian()`.
//'
//' @section Model and estimand of the reduced quadratic:
//' For \eqn{z\sim N_K(0,I)}, `man/bt_gaussian.Rd` specifies the response
//' \eqn{y=o+X\beta+sZA z+e}, with independent
//' \eqn{e\sim N_n(0,s^2W^{-1})}. The target is the quadratic and log
//' determinant left by integrating the conditional likelihood over \eqn{z}
//' at fixed loadings \eqn{A}, before evaluation at \eqn{\beta,s}.
//' For augmented rows the same target uses their current Gaussian kernel.
//'
//' @section Derivation:
//' 1. With `bt_gaussian()` take \eqn{\gamma=R\beta-q}, \eqn{G=I}, \eqn{c=0}.
//'    With `bt_latent_gaussian()` take \eqn{\gamma=\beta} and use its
//'    `G`, `c` and `rss`. In both cases put \eqn{T=[T_0,T_1]} and
//'    \deqn{D_0=\mathrm{rss}-2c^\top\gamma+\gamma^\top G\gamma,\quad b=A^\top(T_0-T_1\gamma).}
//'    Expanding the conditional kernel and standard normal exponent gives
//'    \deqn{-2\log K=D_0/s^2-2z^\top b/s+z^\top Mz,\quad M=I+A^\top S A.}
//' 2. `unpack_loadings()` repeats each factor over its groups. In elimination
//'    order `factorize()` starts block \eqn{ij} at \eqn{M_{ij}}, subtracts
//'    \eqn{\sum_{k<j} L_{ik}L_{jk}^\top}, factors the diagonal remainder
//'    and solves the other blocks against \eqn{L_{jj}^\top}.
//'    Thus \eqn{M=LL^\top} and `logdet` sums the log pivots
//'    \eqn{2\sum_j\log L_{jj}} over scalar diagonals.
//' 3. `project_loadings()` and `solve_forward()` form
//'    \eqn{[h_0,H]=L^{-1}A^\top T} in `rhs`. Complete the square in
//'    \eqn{L^\top z-(h_0-H\gamma)/s}. Integrating with the prior
//'    normalizer contributes \eqn{|M|^{-1/2}}. The remaining numerator is
//'    \deqn{D=D_0-\|h_0-H\gamma\|^2=C+2l^\top\gamma+\gamma^\top B\gamma.}
//' 4. `gram` holds the cross-products of `rhs`. Store
//'    \deqn{B=G-H^\top H,\qquad l=H^\top h_0-c,\qquad C=\mathrm{rss}-h_0^\top h_0}
//'    as the lower triangle by row, `linear` and `constant[0]`, followed
//'    by \eqn{\log|M|} in `constant[1]`. Empty effects give zero corrections.
//'
//' @section What must not change:
//' * The prior supplies the identity in \eqn{M}, even when a loading is zero.
//' * Keep the positive cross term for \eqn{\gamma=R\beta-q}.
//'   The residual scale enters after reduction.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * Exact: `maths/checks/gaussian.wl`
//' * Numerical: `tests/testthat/test-maths-gaussian.R`
//'
//' @param d Plan of row products and block order.
//' @param loadings Lower triangles by column in term order.
//' @param out Destination for the state.
//' @return Writes the state, with infinite constant on failed factorization.
//' @noRd
inline void reduce(const Plan& d, const double* loadings, double* out) {
  const std::size_t r = d.r, columns = r + 1, packed = r*(r + 1)/2;
  std::fill(out, out + d.output(), 0.0);
  double *linear = out + packed, *constant = linear + r;
  Work w;
  std::vector<double> gram(columns*columns, 0.0);
  if (d.K) {
    unpack_loadings(d, loadings, w);
    if (!factorize(d, w)) {
      constant[0] = std::numeric_limits<double>::infinity();
      return;
    }
    project_loadings(d, d.T, columns, w);
    solve_forward(d, columns, w);
    for (std::size_t k = 0; k < d.K; ++k) {
      const double* h = w.rhs.data() + k*columns;
      for (std::size_t i = 0; i < columns; ++i) {
        const double a = h[i];
        if (a != 0.0) for (std::size_t j = 0; j <= i; ++j) gram[i*columns + j] += a*h[j];
      }
    }
  }
  for (std::size_t i = 0, k = 0; i < r; ++i) {
    for (std::size_t j = 0; j <= i; ++j, ++k)
      out[k] = (d.G ? d.G[k] : i == j ? 1.0 : 0.0) - gram[(i + 1)*columns + j + 1];
    linear[i] = gram[(i + 1)*columns] - (d.c ? d.c[i] : 0.0);
  }
  constant[0] = d.rss - gram[0];
  constant[1] = w.logdet;
}

constexpr double kPrecisionFraction = 1e-13;

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Remaining coefficient precision
//'
//' @section Model and estimand of the remaining coefficient precision:
//' For a Gaussian likelihood at fixed loadings, compare the diagonal of
//' the reduced precision in `state` with that of the original Gram matrix
//' `d.G`, or the identity for an orthonormal design.
//'
//' @section Derivation:
//' 1. Integrating a normal random effect subtracts a positive semidefinite
//'    matrix from the original precision. The diagonal entries of the
//'    difference can lose precision by subtraction.
//' 2. Visit the diagonal in packed order. A value below
//'    `kPrecisionFraction` times its original value fails the trial check
//'    in `ReducedSampler::integrated()`.
//'
//' @section What must not change:
//' Leave the entries untouched. `NestedIntercepts::Score::eliminate()`
//' uses the same fraction along each path through its Gaussian messages.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `tests/testthat/test-gaussian-reduced.R` and `maths/checks/variance-components.py`.
//' @noRd
inline bool resolved(const Plan& d, const double* state) {
  for (std::size_t i = 0, k = 0; i < d.r; ++i, k += i + 1) {
    if (state[k] < kPrecisionFraction*(d.G ? d.G[k] : 1.)) return false;
  }
  return true;
}

// The likelihood of a state in the coefficients themselves,
//   -(beta'P beta - 2 beta'h + C) / (2 sd^2).  Returns C.
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Gaussian information in coefficient coordinates
//'
//' Supplies `bt_gaussian_conditional()` and the Gaussian sampler with
//' the quadratic in the original coefficients.
//'
//' @section Model and estimand of coefficient information:
//' For \eqn{y\sim N(o+X\beta,s^2V)} and
//' \eqn{V=W^{-1}+ZA A^\top Z^\top} as in `man/bt_gaussian.Rd`, find the
//' precision numerator \eqn{P}, score numerator \eqn{h} at zero and constant
//' \eqn{C} such that for every \eqn{\beta}
//' \deqn{(y-o-X\beta)^\top V^{-1}(y-o-X\beta)=\beta^\top P\beta-2\beta^\top h+C.}
//' For a latent plan these coefficients refer to its conditional kernel.
//'
//' @section Derivation:
//' 1. From `reduce()` unpack `Q` (the symmetric matrix \eqn{B} there),
//'    `linear` \eqn{l} and constant \eqn{C_0}. Substitute
//'    \eqn{\gamma=R\beta-q}, where \eqn{q} is `qy`, into
//'    \eqn{\gamma^\top Q\gamma+2l^\top\gamma+C_0}.
//' 2. The cross terms combine by symmetry. With local `V` equal to
//'    \eqn{QR} and `u` equal to \eqn{Qq-l}, collect powers of \eqn{\beta}:
//'    \deqn{P=R^\top Q R,\qquad h=R^\top(Qq-l),\qquad C=C_0+q^\top(Qq-2l).}
//'
//' @section What must not change:
//' * `h` has the opposite sign to the linear coefficient in the quadratic.
//' * No inverse of the design or Jacobian is needed. This is substitution
//'   in a likelihood. Divide the quadratic by \eqn{2s^2} in the log density.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * Exact: `maths/checks/gaussian.wl`
//' * Numerical: `tests/testthat/test-maths-gaussian.R`
//'
//' @param d Plan containing the factor and projection.
//' @param state Integrated state from `reduce()`.
//' @param P Destination for the symmetric precision numerator.
//' @param h Destination for the score numerator.
//' @return The scalar constant in the quadratic.
//' @noRd
inline double quadratic(const Plan& d, const double* state, std::vector<double>& P, std::vector<double>& h) {
  const std::size_t r = d.r, p = d.p;
  const double* linear = state + r*(r + 1)/2;
  // V = Q R and u = Q qy - l for the packed symmetric Q
  std::vector<double> Q(r*r), V(r*p, 0.), u(r);
  for (std::size_t i = 0, k = 0; i < r; ++i) for (std::size_t j = 0; j <= i; ++j, ++k) Q[i + r*j] = Q[j + r*i] = state[k];
  double C = linear[r];
  for (std::size_t i = 0; i < r; ++i) {
    double sum = 0.;
    for (std::size_t j = 0; j < r; ++j) sum += Q[j + r*i]*d.qy[j];
    u[i] = sum - linear[i];
    C += d.qy[i]*(sum - 2.*linear[i]);
  }
  for (std::size_t c = 0; c < p; ++c) for (std::size_t j = 0; j < r; ++j) {
    const double a = d.R[j + r*c];
    if (a != 0.) for (std::size_t i = 0; i < r; ++i) V[i + r*c] += Q[i + r*j]*a;
  }
  P.assign(p*p, 0.);
  h.assign(p, 0.);
  for (std::size_t c = 0; c < p; ++c) {
    for (std::size_t i = 0; i < r; ++i) h[c] += d.R[i + r*c]*u[i];
    for (std::size_t e = 0; e <= c; ++e) {
      double sum = 0.;
      for (std::size_t i = 0; i < r; ++i) sum += d.R[i + r*e]*V[i + r*c];
      P[c + p*e] = P[e + p*c] = sum;
    }
  }
  return C;
}

// See `bt_gaussian()` for the sign of the projected residual.
inline void residual_coordinates(const Plan& d, const double* beta, std::vector<double>& gamma) {
  gamma.resize(d.r);
  for (std::size_t i = 0; i < d.r; ++i) gamma[i] = -d.qy[i];
  for (std::size_t j = 0; j < d.p; ++j) if (beta[j] != 0.0) {
    for (std::size_t i = 0; i < d.r; ++i) gamma[i] += d.R[i + d.r*j]*beta[j];
  }
}

// See `bt_gaussian_loglik()` for the density and `bt_latent_gaussian()` for the conditional kernel.
inline double log_density(const Plan& d, const double* beta, double sd, const double* state) {
  constexpr double log_2pi = 1.837877066409345483560659472811235279;
  std::vector<double> gamma;
  residual_coordinates(d, beta, gamma);
  const double* linear = state + d.r*(d.r + 1)/2;
  double quadratic = linear[d.r];
  for (std::size_t i = 0, k = 0; i < d.r; ++i) {
    double row = 0.0;
    for (std::size_t j = 0; j < i; ++j, ++k) row += state[k]*gamma[j];
    quadratic += gamma[i]*(2.0*(row + linear[i]) + state[k++]*gamma[i]);
  }
  return -0.5*(quadratic/(sd*sd) + linear[d.r + 1] + static_cast<double>(d.n)*(log_2pi + 2.0*std::log(sd)) -
               d.log_weight);
}

// Joint conditional draw in term, coefficient, group order (group fastest).
// See `bt_gaussian_effects()` and `bt_latent_gaussian()` for the two scores.
template <class Normal>
void draw_effects(const Plan& d, const double* beta, double sd, const double* loadings, Normal&& normal, double* out) {
  Work w;
  unpack_loadings(d, loadings, w);
  if (!factorize(d, w)) throw std::domain_error("The covariance of the group effects is not representable.");
  std::vector<double> gamma, score(d.K);
  residual_coordinates(d, beta, gamma);
  for (std::size_t k = 0; k < d.K; ++k) {
    const double* t = d.T + k*(d.r + 1);
    double sum = t[0];
    for (std::size_t j = 0; j < d.r; ++j) sum -= t[j + 1]*gamma[j];
    score[k] = sum/sd;
  }
  project_loadings(d, score.data(), 1, w);
  solve_forward(d, 1, w);
  for (double& x : w.rhs) x += normal();
  solve_backward(d, w);
  for (std::size_t k = 0; k < d.K; ++k) out[idx(d.origin, k)] = w.rhs[k];
}

// A row belongs to one group, or has a design row for every group. The term
// then has the number of groups as its 'copies' and one group with all effects.
struct Term {
  const double* Z;
  const int* group;
  std::size_t axes, groups, copies;
};

struct Built {
  std::vector<double> plan;
  std::vector<std::size_t> rank, start;                                   // of a group in the elimination order
  std::map<std::pair<std::size_t, std::size_t>, std::size_t> cell;        // of a block of S
  double work = 0.0;
  bool complete = false;
};

// Greedy minimum-degree elimination of whole groups. Estimate the cost of
// factorization and solves per evaluation, stopping if it exceeds 'limit'.
// See `bt_gaussian()` for the products, membership layout and permutation.
inline Built build(std::size_t n, std::size_t r, std::size_t p, const double* R, const double* qy, double rss,
                   double log_weight, const double* tail, const std::vector<Term>& terms, double limit) {
  Built result;
  const std::size_t B = terms.size(), columns = r + 1;
  std::vector<std::size_t> first(B + 1, 0), offset(B + 1, 0), size, term;
  for (std::size_t b = 0; b < B; ++b) {
    first[b + 1] = first[b] + terms[b].groups;
    offset[b + 1] = offset[b] + terms[b].groups*terms[b].axes;
    size.insert(size.end(), terms[b].groups, terms[b].axes);
    term.insert(term.end(), terms[b].groups, b);
  }
  const std::size_t N = first[B], K = offset[B];
  std::vector<std::set<std::size_t>> neighbors(N);
  for (std::size_t b = 0; b < B; ++b) for (std::size_t i = 0; i < n; ++i) {
    if (terms[b].group[i] < 1 || static_cast<std::size_t>(terms[b].group[i]) > terms[b].groups)
      throw std::domain_error("Invalid group index.");
    const std::size_t I = first[b] + terms[b].group[i] - 1;
    for (std::size_t a = 0; a < b; ++a) {
      const std::size_t J = first[a] + terms[a].group[i] - 1;
      neighbors[I].insert(J);
      neighbors[J].insert(I);
    }
  }
  std::vector<std::size_t> order, &rank = result.rank;
  rank.resize(N);
  std::vector<std::vector<std::size_t>> below(N);
  std::set<std::pair<std::size_t, std::size_t>> queue;
  auto degree = [&](std::size_t I) {
    std::size_t sum = 0;
    for (std::size_t J : neighbors[I]) sum += size[J];
    return sum;
  };
  std::vector<std::size_t> deg(N);
  std::size_t left = K;
  for (std::size_t I = 0; I < N; ++I) queue.insert({deg[I] = degree(I), I});
  while (!queue.empty()) {
    const auto [dI, I] = *queue.begin();
    if (dI + size[I] == left) {
      // The rest is one dense block. Any order gives the same fill.
      const double m = static_cast<double>(left);
      result.work += m*m*m/3.0 + m*m*columns;
      if (result.work > limit) return result;
      std::vector<std::size_t> rest;
      for (auto const& entry : queue) rest.push_back(entry.second);
      for (std::size_t j = 0; j < rest.size(); ++j) {
        rank[rest[j]] = order.size();
        order.push_back(rest[j]);
        below[rest[j]].assign(rest.begin() + static_cast<std::ptrdiff_t>(j) + 1, rest.end());
      }
      break;
    }
    queue.erase(queue.begin());
    const double q = static_cast<double>(size[I]), m = static_cast<double>(dI);
    result.work += q*(q*q/3.0 + q*m + m*m/2.0 + (q + m)*columns + columns*columns/2.0);
    if (result.work > limit) return result;
    rank[I] = order.size();
    order.push_back(I);
    left -= size[I];
    const std::vector<std::size_t> around(neighbors[I].begin(), neighbors[I].end());
    below[I] = around;
    for (std::size_t J : around) {
      queue.erase({deg[J], J});
      neighbors[J].erase(I);
      for (std::size_t L : around) if (L != J) neighbors[J].insert(L);
      queue.insert({deg[J] = degree(J), J});
    }
  }
  // Symbolic factor in elimination order, diagonal block first.
  std::vector<std::size_t> &start = result.start, Lp(N + 1, 0), Li, Lx(1, 0);
  start.assign(N + 1, 0);
  auto& cell = result.cell;
  for (std::size_t j = 0; j < N; ++j) {
    const std::size_t J = order[j];
    start[j + 1] = start[j] + size[J];
    std::vector<std::size_t> rows{j};
    for (std::size_t I : below[J]) rows.push_back(rank[I]);
    std::sort(rows.begin(), rows.end());
    for (std::size_t row : rows) {
      cell[{row, j}] = Lx.back();
      Li.push_back(row);
      Lx.push_back(Lx.back() + size[order[row]]*size[J]);
    }
    Lp[j + 1] = Li.size();
  }
  std::vector<double> S(Lx.back(), 0.0), T(K*columns, 0.0), origin(K, 0.0);
  for (std::size_t b = 0; b < B; ++b) for (std::size_t i = 0; i < n; ++i) {
    const std::size_t qb = terms[b].axes, I = rank[first[b] + terms[b].group[i] - 1];
    for (std::size_t k = 0; k < qb; ++k) {
      const double z = terms[b].Z[i + n*k];
      if (z == 0.0) continue;
      double* row = T.data() + (start[I] + k)*columns;
      for (std::size_t c = 0; c < columns; ++c) row[c] += z*tail[i + n*c];
    }
    for (std::size_t a = 0; a <= b; ++a) {
      const std::size_t qa = terms[a].axes, J = rank[first[a] + terms[a].group[i] - 1];
      const bool swap = I < J;
      double* s = S.data() + cell.at(swap ? std::make_pair(J, I) : std::make_pair(I, J));
      for (std::size_t k = 0; k < qb; ++k) for (std::size_t l = 0; l < qa; ++l) {
        const double value = terms[b].Z[i + n*k]*terms[a].Z[i + n*l];
        s[swap ? l + qa*k : k + qb*l] += value;
      }
    }
  }
  for (std::size_t b = 0; b < B; ++b) for (std::size_t g = 0; g < terms[b].groups; ++g) {
    for (std::size_t k = 0; k < terms[b].axes; ++k)
      origin[start[rank[first[b] + g]] + k] = static_cast<double>(offset[b] + g + terms[b].groups*k);
  }
  std::vector<double> axes(B), copies(B), load(B + 1, 0.0);
  for (std::size_t b = 0; b < B; ++b) {
    axes[b] = static_cast<double>(terms[b].axes);
    copies[b] = static_cast<double>(terms[b].copies);
    const double own = axes[b]/copies[b];
    load[b + 1] = load[b] + own*(own + 1.0)/2.0;
  }
  auto& v = result.plan;
  auto count = [](std::size_t x) { return static_cast<double>(x); };
  v = {kVersion, count(n), count(r), count(p), count(K), count(N), count(B), load[B], count(Li.size()),
       count(S.size()), rss, log_weight};
  auto put = [&](auto const& x) { for (auto y : x) v.push_back(static_cast<double>(y)); };
  v.insert(v.end(), R, R + r*p);
  v.insert(v.end(), qy, qy + r);
  put(T);
  for (std::size_t J : order) v.push_back(count(size[J]));
  for (std::size_t J : order) v.push_back(count(term[J]));
  put(start); put(axes); put(copies); put(load); put(Lp); put(Li); put(Lx); put(S); put(origin);
  result.complete = true;
  return result;
}

} // namespace reduced
} // namespace bt
#endif
