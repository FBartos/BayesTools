#ifndef BAYESTOOLS_GAUSSIAN_JOINT_H
#define BAYESTOOLS_GAUSSIAN_JOINT_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace bt {

// X is n by p in R/JAGS column-major order. Positive group indices refer
// to one Bernoulli node per term, including all columns of a factor.
// Group zero means that the coefficient is always in the model.
struct GaussianJointData {
  std::size_t n, p, groups;
  const double *y, *X, *precision, *offset, *mean, *sd;
  const int *group;
};

namespace gaussian_detail {

// See gaussian_collapsed() for the factor, mode and log penalty.
struct Conditional {
  std::vector<std::size_t> active;
  std::vector<double> lower, mode, residual;
  double penalty;
};

// See gaussian_joint_update() for the active set.
inline bool included(const GaussianJointData& d, std::size_t j,
                     const std::vector<int>& gates) {
  const int group = d.group[j];
  return group == 0 || gates[group - 1] == 1;
}

inline void require_finite(double x) {
  if (!std::isfinite(x)) {
    throw std::domain_error("Nonfinite Gaussian update. Check outcome, predictor and prior units.");
  }
}

} // namespace gaussian_detail

// See apply() for the map of each column-major covariance block.
struct GaussianWhitening {
  std::vector<double> y, X, unit, factor;

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Whitening a Gaussian proposal
  //'
  //' Supply unit-precision rows to the working regression in `fit_working_chart()`.
  //'
  //' @section Model and estimand of the working covariance:
  //' For fixed parameters outside a gate, take working residuals
  //' \eqn{r=y-o-X\beta-u e} with independent blocks
  //' \eqn{r_b\sim N(0,V_b)}. The optional loading `extra_vec` multiplies one
  //' cluster innovation within each block. Preserve the quadratic form and the
  //' posterior odds between the transported states of `Kernel::finite()`.
  //'
  //' @section Derivation:
  //' 1. A positive block order supplies \eqn{V_b}. Factor its lower triangle as
  //'    \eqn{V_b=L_b L_b^\top}. A negative order supplies `lower` \eqn{L_b} directly.
  //' 2. Forward substitution on \eqn{y-o}, every column of `X` and any loading
  //'    gives residual \eqn{L_b^{-1}r_b} at zero offset and unit precision.
  //'    With \eqn{L} block diagonal the working density on the original rows is
  //' \deqn{(2\pi)^{-n/2}|L|^{-1}\exp(-\|L^{-1}r\|^2/2).}
  //' 3. For the gate move, `gaussian_detail::condition()` gives
  //'    mode \eqn{\hat v}, diagonal scaling \eqn{H} and precision factor \eqn{F}.
  //'    Write the closed slab as \eqn{m+D z} with prior SD matrix \eqn{D}.
  //'    Its open value and the absolute determinant of this change are
  //' \deqn{m+DH^{-1}(\hat v+F^{-\top}z),\qquad J=1/(|H||F|).}
  //' 4. Opening also moves the innovation of each cluster by the change of
  //'    its conditional mean. For whitened rows with loadings \eqn{u_i} and
  //'    precisions \eqn{w_i} let \eqn{h_g=1+\sum_{i\in g}w_i u_i^2} (`info`).
  //' \deqn{e_g^{(1)}=e_g^{(0)}+\Delta_g,\qquad \Delta_g=-h_g^{-1}\sum_{i\in g}w_i u_i X_i\beta^{(1)}.}
  //'    The closed slab does not enter the predictor, so only the open value
  //'    \eqn{\beta^{(1)}} counts. With the closed slab \eqn{\beta^{(0)}=m+Dz}
  //'    the map from \eqn{(\beta^{(0)},e^{(0)})} to \eqn{(\beta^{(1)},e^{(1)})}
  //'    is block triangular with an identity block for \eqn{e}, so its
  //'    determinant is \eqn{J}.
  //' 5. The reverse map inverts the slab and then subtracts the same
  //'    \eqn{\Delta_g}. Both directions need the same \eqn{y-o}, loading and
  //'    \eqn{V_b}, so `Kernel::finite()` removes the gated columns and the cluster
  //'    term from the predictor before the fit.
  //' 6. For full graph densities \eqn{\pi_0,\pi_1} at the paired states the
  //'    odds are \eqn{R=J\pi_1/\pi_0}. Enumeration selects open with
  //'    probability \eqn{R/(1+R)}, a Gibbs step between the two states.
  //'
  //' @section What must not change:
  //' Use the graph density even when the working covariance is approximate.
  //' Only the slab Jacobian enters `log_jac`. Whitening changes the working
  //' data, not the sampled coordinates.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-cpp20-abi-codec.R` and `maths/checks/gaussian-joint.wl`.
  //' @noRd
  void apply(GaussianJointData& d, const double* block, std::size_t available,
             double* extra_vec = nullptr) {
    const std::size_t n = d.n;
    y.resize(n);
    X.assign(d.X, d.X + n * d.p);
    unit.assign(n, 1.);
    for (std::size_t i = 0; i < n; ++i) y[i] = d.y[i] - d.offset[i];
    std::size_t start = 0;
    while (start < n) {
      if (!available) throw std::domain_error("Missing Gaussian covariance block.");
      const double header = *block++;
      --available;
      const double order = std::abs(header);
      if (!(order > 0 && order <= n - start && order == std::floor(order)))
        throw std::domain_error("Invalid Gaussian covariance block order.");
      const std::size_t k = static_cast<std::size_t>(order);
      if (available / k < k) throw std::domain_error("Incomplete Gaussian covariance block.");
      const double* lower = block;
      if (header > 0) {
        factor.resize(k*k);
        for (std::size_t j = 0; j < k; ++j) {
          for (std::size_t i = j; i < k; ++i) {
            double value = block[i + k*j];
            for (std::size_t h = 0; h < j; ++h) value -= factor[i + k*h] * factor[j + k*h];
            if (i == j && !(value > 0))
              throw std::domain_error("The working Gaussian covariance is not positive definite.");
            factor[i + k*j] = i == j ? std::sqrt(value) : value / factor[j + k*j];
          }
        }
        lower = factor.data();
      }
      auto solve = [&](double* v) {
        for (std::size_t i = 0; i < k; ++i) {
          for (std::size_t j = 0; j < i; ++j) v[i] -= lower[i + k*j] * v[j];
          v[i] /= lower[i + k*i];
        }
      };
      solve(y.data() + start);
      for (std::size_t j = 0; j < d.p; ++j) solve(X.data() + start + n*j);
      if (extra_vec) solve(extra_vec + start);
      block += k*k;
      available -= k*k;
      start += k;
    }
    if (available) throw std::domain_error("Unexpected Gaussian covariance block.");
    d.y = y.data();
    d.X = X.data();
    d.offset = nullptr;
    d.precision = unit.data();
  }
};

// See integrate() for the cluster likelihood and conditional draw.
struct GaussianClusters {
  std::vector<std::size_t> owner;
  std::vector<double> y, X, precision, information, score, gain;

  void initialize(const double* membership, std::size_t n, std::size_t k) {
    owner.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
      double group = membership[i];
      if (!(group >= 1 && group <= k && group == std::floor(group)))
        throw std::domain_error("Invalid Gaussian cluster index.");
      owner[i] = static_cast<std::size_t>(group) - 1;
    }
    information.resize(k);
  }

  // See integrate() for the map of one more column of the same data.
  void transform(const GaussianJointData& d, const double* loading, const double* src, double* dest,
                 const double* offset = nullptr) {
    score.assign(information.size(), 0.);
    for (std::size_t i = 0; i < d.n; ++i) {
      double& b = score[owner[i]];
      const double value = src[i] - (offset ? offset[i] : 0.);
      dest[i] = value - gain[i]*b;
      b += loading[i]*d.precision[i]*value;
    }
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Integrating one shared innovation per cluster
  //'
  //' Transform the rows for `gaussian_collapsed()` and save the conditional precision.
  //'
  //' @section Model and estimand of the cluster transformation:
  //' Given coefficients and scales, write \eqn{r_i=y_i-o_i-X_i\beta=u_i e_g+\epsilon_i}
  //' for `owner` \eqn{g}, `loading` \eqn{u_i}, independent \eqn{e_g\sim N(0,1)}
  //' and independent errors \eqn{\epsilon_i\sim N(0,1/w_i)}.
  //' Return independent rows with the same marginal likelihood as
  //' `bt_gaussian_loglik()` for this model. `restore()` draws the innovations
  //' given the final coefficients as in `bt_gaussian_effects()`.
  //'
  //' @section Derivation:
  //' 1. Within each cluster start `information` \eqn{h=1} and `score` \eqn{b=0}.
  //'    Before row \eqn{i}, the conditional law is \eqn{N(b/h,1/h)}.
  //'    Set \eqn{a=\sqrt{w_i}u_i}, \eqn{h'=h+a^2}, \eqn{b'=b+w_i u_i r_i}.
  //' 2. The following rotation of the two standardized residuals has determinant
  //'    \eqn{(h+a^2)/h'=1}. It preserves their sum of squares.
  //' \deqn{\frac{1}{\sqrt{h'}}\begin{pmatrix}\sqrt h&-a\\a&\sqrt h\end{pmatrix}
  //' \begin{pmatrix}\sqrt h(e_g-b/h)\\\sqrt{w_i}(r_i-u_i e_g)\end{pmatrix}
  //' =\begin{pmatrix}\sqrt{h'}(e_g-b'/h')\\\sqrt{w_i h/h'}(r_i-u_i b/h)\end{pmatrix}.}
  //' 3. Integrating the first normal leaves `precision` \eqn{p_i=w_i h/h'}
  //'    and residual \eqn{t_i=r_i-u_i b/h}. The unscaled row map is unit
  //'    triangular. Its density on the original rows is
  //' \deqn{(2\pi)^{-n/2}\prod_i\sqrt{p_i}\,\exp(-\tfrac12\sum_i p_i t_i^2),
  //' \qquad \prod_i p_i=\prod_i w_i/\prod_g h_{g,\mathrm{final}}.}
  //' 4. `transform()` applies this linear map separately to \eqn{y-o}, `X` and
  //'    any slope using `gain` \eqn{u_i/h}. On the original rows `restore()`
  //'    recomputes the final score and draws \eqn{b/h+\xi/\sqrt h}, \eqn{\xi\sim N(0,1)}.
  //'
  //' @section What must not change:
  //' Accumulate scores from the input rows. Keep the precision determinant
  //' when scales or loadings change.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-maths-gaussian-joint.R` and `maths/checks/gaussian-joint.wl`.
  //' @noRd
  GaussianJointData integrate(GaussianJointData d, const double* loading) {
    std::fill(information.begin(), information.end(), 1.);
    y.resize(d.n);
    X.resize(d.n*d.p);
    precision.resize(d.n);
    gain.resize(d.n);
    for (std::size_t i = 0; i < d.n; ++i) {
      double& h = information[owner[i]];
      const double u = loading[i], w = d.precision[i];
      if (!(w > 0)) throw std::domain_error("Invalid Gaussian precision.");
      gain[i] = u / h;
      const double before = h;
      h += u*u*w;
      precision[i] = w * (before / h);
    }
    transform(d, loading, d.y, y.data(), d.offset);
    for (std::size_t j = 0; j < d.p; ++j) transform(d, loading, d.X + j*d.n, X.data() + j*d.n);
    d.y = y.data();
    d.X = X.data();
    d.precision = precision.data();
    d.offset = nullptr;
    return d;
  }

  // See integrate() for the conditional law on the original rows.
  template<class RNG>
  void restore(const GaussianJointData& d, const double* loading, const int* gates,
               const double* beta, double* innovations, RNG& rng) {
    score.assign(information.size(), 0.);
    for (std::size_t i = 0; i < d.n; ++i) {
      double residual = d.y[i] - d.offset[i];
      for (std::size_t j = 0; j < d.p; ++j) {
        if (!d.group[j] || gates[d.group[j]-1]) residual -= d.X[i+j*d.n]*beta[j];
      }
      score[owner[i]] += d.precision[i] * loading[i] * residual;
    }
    for (std::size_t g = 0; g < score.size(); ++g) {
      innovations[g] = score[g]/information[g] + rng.normal()/std::sqrt(information[g]);
      gaussian_detail::require_finite(innovations[g]);
    }
  }
};

// Scratch storage belongs to one chain. No computed state is reused
// across iterations: both the precision and offset can change.
struct GaussianJointWorkspace {
  GaussianWhitening whiten;
  GaussianClusters clusters;
  std::vector<double> weighted, centered, columns, shift, gram;
  std::vector<double> scale, inverse, log_scale, noise, raw;
  std::vector<int> gates;
  gaussian_detail::Conditional current, trial;
};

namespace gaussian_detail {

// See gaussian_collapsed() for the scaled columns and Gram matrix.
inline void prepare(const GaussianJointData& d, GaussianJointWorkspace& w) {
  const std::size_t n = d.n, p = d.p;
  if (!n || !p || d.groups > p || std::max(n, p) > std::numeric_limits<std::size_t>::max() / p ||
      !d.y || !d.X || !d.precision || !d.mean || !d.sd || !d.group) {
    throw std::domain_error("Incomplete Gaussian update declaration.");
  }
  w.weighted.resize(n);
  w.centered.resize(n);
  w.columns.resize(n*p);
  w.gram.resize(p*p);
  w.scale.resize(p);
  w.inverse.resize(p);
  w.log_scale.resize(p);
  bool shifted = false;
  for (std::size_t j = 0; j < p; ++j) {
    if (d.group[j] < 0 || static_cast<std::size_t>(d.group[j]) > d.groups ||
        !(d.sd[j] > 0) || !std::isfinite(d.sd[j]) || !std::isfinite(d.mean[j])) {
      throw std::domain_error("Invalid Gaussian coefficient prior or indicator.");
    }
    shifted = shifted || d.mean[j] != 0;
  }
  w.shift.resize(shifted ? n*p : 0);
  for (std::size_t i = 0; i < n; ++i) {
    if (!(d.precision[i] > 0) || !std::isfinite(d.precision[i])) {
      throw std::domain_error("Gaussian observation precisions must be finite and positive.");
    }
    w.weighted[i] = std::sqrt(d.precision[i]);
    w.centered[i] = w.weighted[i] * (d.y[i] - (d.offset ? d.offset[i] : 0.));
    require_finite(w.centered[i]);
  }
  for (std::size_t j = 0; j < p; ++j) {
    double* col = w.columns.data() + n*j;
    double norm = 0.;
    for (std::size_t i = 0; i < n; ++i) {
      const double x = w.weighted[i] * d.X[i + n*j];
      if (shifted) w.shift[i + n*j] = x * d.mean[j];
      col[i] = x * d.sd[j];
      norm += col[i] * col[i];
    }
    require_finite(norm);
    w.log_scale[j] = .5 * std::log1p(norm);
    w.inverse[j] = 1. / std::sqrt(1. + norm);
    w.scale[j] = d.sd[j] * w.inverse[j];
    if (!(w.scale[j] > 0)) throw std::domain_error("The Gaussian posterior scale is not representable.");
    for (std::size_t i = 0; i < n; ++i) col[i] *= w.inverse[j];
    w.gram[j*p+j] = 1.;
    for (std::size_t k = 0; k < j; ++k) {
      const double* previous = w.columns.data() + n*k;
      double sum = 0.;
      for (std::size_t i = 0; i < n; ++i) sum += col[i] * previous[i];
      w.gram[j*p+k] = sum;
    }
  }
}

// See gaussian_collapsed() for the transpose solve used for modes and draws.
inline void solve_transpose(const Conditional& fit, std::vector<double>& x) {
  const std::size_t k = fit.active.size();
  for (std::size_t j = k; j-- > 0;) {
    double sum = x[j];
    for (std::size_t h = j+1; h < k; ++h) sum -= fit.lower[h*k+j] * x[h];
    x[j] = sum / fit.lower[j*k+j];
  }
}

// See gaussian_collapsed() for the active factorization and penalty.
inline void condition(const GaussianJointData& d, const GaussianJointWorkspace& w,
                      Conditional& fit) {
  const std::size_t n = d.n;
  fit.active.clear();
  fit.residual = w.centered;
  for (std::size_t j = 0; j < d.p; ++j) {
    if (!included(d, j, w.gates)) continue;
    fit.active.push_back(j);
    if (d.mean[j] != 0.) {
      for (std::size_t i = 0; i < n; ++i) fit.residual[i] -= w.shift[i+n*j];
    }
  }
  const std::size_t k = fit.active.size();
  fit.lower.resize(k*k);
  fit.mode.resize(k);
  fit.penalty = 0.;
  for (std::size_t a = 0; a < k; ++a) {
    const std::size_t j = fit.active[a];
    const double* col = w.columns.data() + n*j;
    double rhs = 0.;
    for (std::size_t i = 0; i < n; ++i) rhs += col[i] * fit.residual[i];
    double* row = fit.lower.data() + k*a;
    for (std::size_t b = 0; b < a; ++b) {
      const double* prior = fit.lower.data() + k*b;
      double sum = w.gram[j*d.p + fit.active[b]];
      for (std::size_t t = 0; t < b; ++t) sum -= row[t]*prior[t];
      row[b] = sum / prior[b];
      rhs -= row[b] * fit.mode[b];
    }
    double diagonal = 1.;
    for (std::size_t b = 0; b < a; ++b) diagonal -= row[b]*row[b];
    if (!(diagonal > 32. * k * std::numeric_limits<double>::epsilon())) {
      throw std::domain_error("Unresolved Gaussian precision. Check collinear predictors and prior scales.");
    }
    row[a] = std::sqrt(diagonal);
    fit.mode[a] = rhs / row[a];
    fit.penalty += w.log_scale[j] + std::log(row[a]);
  }
  solve_transpose(fit, fit.mode);
  for (std::size_t a = 0; a < k; ++a) {
    const std::size_t j = fit.active[a];
    const double centered = fit.mode[a] * w.inverse[j];
    fit.penalty += .5 * centered * centered;
    const double* col = w.columns.data() + n*j;
    for (std::size_t i = 0; i < n; ++i) fit.residual[i] -= col[i] * fit.mode[a];
  }
  require_finite(fit.penalty);
}

// See gaussian_joint_update() for the sign of the log likelihood ratio.
inline double log_ratio(const Conditional& proposed, const Conditional& current) {
  double answer = current.penalty - proposed.penalty;
  for (std::size_t i = 0; i < current.residual.size(); ++i) {
    const double before = current.residual[i], after = proposed.residual[i];
    answer += .5 * (before-after) * (before+after);
  }
  require_finite(answer);
  return answer;
}

} // namespace gaussian_detail

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Gaussian likelihood conditional on the gates
//'
//' Integrate the location coefficients in scaled prior coordinates.
//'
//' @section Model and estimand of the collapsed log likelihood:
//' Fix the gates and scales. Restrict `X`, `mean` \eqn{m} and the diagonal
//' matrix \eqn{D} of prior SDs to `active` columns. For diagonal `precision`
//' \eqn{W}, offset \eqn{o}, \eqn{\beta\sim N(m,D^2)} and
//' \eqn{y\mid\beta\sim N(o+X\beta,W^{-1})}, return
//' \eqn{\log p(y\mid G,\mathrm{scales})+n\log(2\pi)/2}.
//' This is the likelihood part of `.configuration_laws()`. Closed slabs
//' integrate to one.
//'
//' @section Derivation:
//' 1. `gaussian_detail::prepare()` forms \eqn{A=W^{1/2}XD}, `inverse` \eqn{1/h_j} with
//'    \eqn{h_j=\sqrt{1+A_j^\top A_j}}, and `columns` \eqn{B=AH^{-1}}
//'    for \eqn{H=\mathrm{diag}(h)}. In \eqn{\beta=m+DH^{-1}v}, the Jacobian
//'    \eqn{|D|/|H|} leaves prior density
//'    \eqn{(2\pi)^{-k/2}|H|^{-1}\exp(-\|H^{-1}v\|^2/2)} for \eqn{k} active columns.
//' 2. `gaussian_detail::condition()` subtracts their `shift` from `centered` to get
//'    \eqn{r=W^{1/2}(y-o-Xm)}. The unit-diagonal `gram` has lower factor
//'    `lower` \eqn{F}. Two triangular solves give `mode` \eqn{\hat v} from
//' \deqn{FF^\top=H^{-2}+B^\top B,\qquad FF^\top\hat v=B^\top r.}
//' 3. The joint quadratic splits into
//'    \eqn{\|F^\top(v-\hat v)\|^2+\|r-B\hat v\|^2+\|H^{-1}\hat v\|^2}.
//'    The integral of the first exponential is \eqn{(2\pi)^{k/2}/|F|}.
//'    Thus `residual` is \eqn{e=r-B\hat v}, `penalty` is
//'    \eqn{P=\sum_j\log(h_j F_{jj})+\|H^{-1}\hat v\|^2/2}, and `result` is
//' \deqn{\ell=\tfrac12\sum_i\log W_{ii}-P-\tfrac12 e^\top e.}
//'
//' @section What must not change:
//' Keep the precision term for changing scales, e.g. \eqn{W_{ii}=1/(v_i+\tau^2)}
//' for known variances \eqn{v_i}. Evaluate residuals directly to avoid
//' subtracting large fitted and total sums of squares. Add priors separately.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `tests/testthat/test-generic-samplers.R`, `tests/testthat/test-maths-gaussian-joint.R`
//' and `maths/checks/gaussian-joint.wl`.
//' @noRd
inline double gaussian_collapsed(const GaussianJointData& d, const int* gates,
                                 GaussianJointWorkspace& w) {
  using namespace gaussian_detail;
  if (d.groups && !gates) throw std::domain_error("Missing Gaussian indicator state.");
  prepare(d, w);
  w.gates.resize(d.groups);
  for (std::size_t g = 0; g < d.groups; ++g) {
    if (gates[g] != 0 && gates[g] != 1) throw std::domain_error("Invalid Gaussian indicator.");
    w.gates[g] = gates[g];
  }
  condition(d, w, w.current);
  double result = -w.current.penalty;
  for (std::size_t i = 0; i < d.n; ++i) {
    const double residual = w.current.residual[i];
    result += .5 * (std::log(d.precision[i]) - residual * residual);
  }
  require_finite(result);
  return result;
}

// See gaussian_slope() for the derivatives.
struct GaussianSlope { double score, information; };

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Score and information for an additive slope
//'
//' Evaluate the collapsed likelihood for any change in the bias slope.
//'
//' @section Model and estimand of the slope update:
//' Keep gates and scales fixed in `gaussian_collapsed()`. With the current
//' slope already in the offset, let \eqn{d=y-o-Xm},
//' \eqn{C=W^{-1}+XD^2 X^\top}. For the change \eqn{o\mapsto o+t z},
//' return `score` \eqn{S=\ell'(0)} and `information` \eqn{I=-\ell''(0)}.
//'
//' @section Derivation:
//' 1. Expand \eqn{-(d-tz)^\top C^{-1}(d-tz)/2}. The determinant is constant.
//' \deqn{\ell(t)-\ell(0)=t(S-t I/2),\qquad S=z^\top C^{-1}d,\quad I=z^\top C^{-1}z.}
//' 2. For input \eqn{x}, stack `residual` and `mode` times `inverse` from
//'    `gaussian_detail::condition()` as \eqn{T x=(W^{1/2}x-B\hat v_x,H^{-1}\hat v_x)}.
//'    The collapsed quadratic gives \eqn{\|T x\|^2=x^\top C^{-1}x}.
//' 3. The solves are linear, so polarization gives \eqn{S=(Tz)^\top Td}
//'    and \eqn{I=\|Tz\|^2}. Use `current` for \eqn{d} and `trial` for \eqn{z},
//'    clearing `shift` for the latter. The slice adds the candidate log prior.
//'
//' @section What must not change:
//' Apply `GaussianClusters::integrate()`'s map to `z` too. Keep both prior terms.
//' A change in the residual SD changes \eqn{C} and needs a new integral.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `tests/testthat/test-generic-samplers.R`, `tests/testthat/test-maths-gaussian-joint.R`
//' and `maths/checks/gaussian-joint.wl`.
//' @noRd
inline GaussianSlope gaussian_slope(const GaussianJointData& d, const double* z,
                                    const int* gates, GaussianJointWorkspace& w) {
  using namespace gaussian_detail;
  gaussian_collapsed(d, gates, w);
  // The regression of z on the same columns, without their prior means
  for (std::size_t i = 0; i < d.n; ++i) w.centered[i] = w.weighted[i] * z[i];
  std::fill(w.shift.begin(), w.shift.end(), 0.);
  condition(d, w, w.trial);
  GaussianSlope slope{0., 0.};
  for (std::size_t i = 0; i < d.n; ++i) {
    slope.score += w.trial.residual[i] * w.current.residual[i];
    slope.information += w.trial.residual[i] * w.trial.residual[i];
  }
  for (std::size_t a = 0; a < w.current.active.size(); ++a) {
    const double inverse = w.inverse[w.current.active[a]];
    const double prior = w.trial.mode[a] * inverse;
    slope.score += prior * w.current.mode[a] * inverse;
    slope.information += prior * prior;
  }
  require_finite(slope.score);
  require_finite(slope.information);
  return slope;
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Joint update of Gaussian gates and slabs
//'
//' Complete the collapsed sweep in `gaussian()` of `src/samplers.cpp`.
//'
//' @section Model and estimand of the joint Gaussian update:
//' Preserve the conditional posterior of `bt_model()` given all other nodes.
//' Independent gates \eqn{G_g\sim\mathrm{Bernoulli}(p_g)} have probabilities
//' `inclusion`. A column is active if `group` is zero or its gate is open.
//' With independent raw slabs \eqn{\beta_j\sim N(m_j,s_j^2)}, the likelihood
//' uses only active columns as in `gaussian_collapsed()`. Write \eqn{\lambda}
//' for the scale and slope state and \eqn{q} for its prior factors. Integrating
//' clusters and slabs gives the target
//' \deqn{\pi(G,\lambda\mid y)\propto q(\lambda)\exp\{\ell(G,\lambda)\}
//' \prod_g p_g^{G_g}(1-p_g)^{1-G_g}.}
//'
//' @section Derivation:
//' 1. Before this call, `gaussian()` enumerates scale indicators by their two
//'    log masses and samples active continuous coordinates by slice sampling.
//'    For an increment \eqn{t}, use the new integral or `gaussian_slope()`
//'    and all changing log priors. For log target \eqn{f} and uniform \eqn{U},
//'    `line()` accepts within the slice
//'    \eqn{f(\lambda+t)-f(\lambda)\ge\log U}, shrinking on rejection.
//'    The fixed direction scale contributes a constant Jacobian.
//' 2. Here `log_ratio()` gives \eqn{\Delta=\ell_{\rm trial}-\ell_{\rm current}}
//'    by differencing penalties and factoring each difference of squares.
//'    With gate state `old` \eqn{a}, the conditional log odds are
//' \deqn{\log(p_g/(1-p_g))+(1-2a)\Delta.}
//' 3. Compare a fresh uniform logit to these log odds. The probabilities
//'    are those of `bt_gaussian_inclusion()`. In this Gibbs step the posterior
//'    and reverse proposal ratios cancel. Update `current` immediately.
//' 4. For the final gates, draw \eqn{\xi\sim N(0,I)}. With the factor and
//'    mode of `gaussian_collapsed()`, `noise` is \eqn{F^{-\top}\xi} and
//' \deqn{\beta_{\rm active}=m+DH^{-1}(\hat v+F^{-\top}\xi).}
//'    Refresh dormant slabs independently from their priors. The caller
//'    restores cluster innovations last.
//'
//' @section What must not change:
//' Integrate every slab for each gate, even those belonging to other terms.
//' A closed gate suppresses the physical contribution only.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `tests/testthat/test-maths-gaussian-joint.R` and `tests/testthat/test-generic-samplers.R`.
//' @noRd
template<class RNG>
void gaussian_joint_update(const GaussianJointData& d, const double* inclusion,
                           int* gates, double* beta, RNG& rng, GaussianJointWorkspace& w) {
  using namespace gaussian_detail;
  if (!beta || (d.groups && (!gates || !inclusion))) {
    throw std::domain_error("Missing Gaussian update states.");
  }
  prepare(d, w);
  w.gates.resize(d.groups);
  for (std::size_t g = 0; g < d.groups; ++g) {
    if ((gates[g] != 0 && gates[g] != 1) || !(inclusion[g] > 0 && inclusion[g] < 1)) {
      throw std::domain_error("Invalid Gaussian indicator or inclusion probability.");
    }
    w.gates[g] = gates[g];
  }
  condition(d, w, w.current);
  for (std::size_t g = 0; g < d.groups; ++g) {
    const int old = w.gates[g];
    w.gates[g] = 1-old;
    condition(d, w, w.trial);
    const double change = log_ratio(w.trial, w.current);
    const double log_odds = std::log(inclusion[g]) - std::log1p(-inclusion[g]) + (old ? -change : change);
    const double u = rng.uniform();
    if (!(u >= 0. && u <= 1.)) throw std::domain_error("Invalid Gaussian indicator variate.");
    const int next = std::log(u) - std::log1p(-u) < log_odds;
    w.gates[g] = next;
    if (next != old) std::swap(w.current, w.trial);
  }
  const std::size_t k = w.current.active.size();
  w.noise.resize(k);
  for (double& value : w.noise) value = rng.normal();
  solve_transpose(w.current, w.noise);
  w.raw.resize(d.p);
  std::size_t active = 0;
  for (std::size_t j = 0; j < d.p; ++j) {
    const bool on = included(d, j, w.gates);
    const double value = on ? w.current.mode[active] + w.noise[active] : rng.normal();
    if (on) ++active;
    w.raw[j] = std::fma(on ? w.scale[j] : d.sd[j], value, d.mean[j]);
    require_finite(w.raw[j]);
  }
  std::copy(w.raw.begin(), w.raw.end(), beta);
  if (d.groups) std::copy(w.gates.begin(), w.gates.end(), gates);
}

// See gaussian_joint_update() above for the same sweep with reusable storage.
template<class RNG>
void gaussian_joint_update(const GaussianJointData& d, const double* inclusion,
                           int* gates, double* beta, RNG& rng) {
  GaussianJointWorkspace w;
  gaussian_joint_update(d, inclusion, gates, beta, rng, w);
}

} // namespace bt
#endif
