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

struct Conditional {
  std::vector<std::size_t> active;
  std::vector<double> lower, mode, residual;
  double penalty;
};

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

// A proposal may use the same observation blocks as the likelihood.
// Work with L^-1(y - offset) and L^-1 X, where L L' = covariance.
// Each block is stored as its order and its column-major entries. For
// known covariance the compiler can supply L directly (negative order).
struct GaussianWhitening {
  std::vector<double> y, X, unit, factor;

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

// Integrate a standard-normal innovation shared by each cluster. A running
// scalar normal regression gives the triangular whitening of y and every
// column of X in O(n p). Restore the innovations given the final location.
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

  // The whitening of one more column, after integrate() of the same d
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

// Work in independent N(0,1) prior coordinates. With W = diag(precision),
// A = sqrt(W) X diag(sd), divide columns by h_j = sqrt(1 + A_j' A_j).
// The resulting precision has diagonal one, including empty columns.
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

inline void solve_transpose(const Conditional& fit, std::vector<double>& x) {
  const std::size_t k = fit.active.size();
  for (std::size_t j = k; j-- > 0;) {
    double sum = x[j];
    for (std::size_t h = j+1; h < k; ++h) sum -= fit.lower[h*k+j] * x[h];
    x[j] = sum / fit.lower[j*k+j];
  }
}

// For the selected columns, beta = m + diag(sd / h) v.
// Compute L L' = diag(1/h^2) + B' B with B = A diag(1/h).
// The Gaussian integral is proportional to
//   exp(-(||r - B v_hat||^2 + ||v_hat / h||^2)/2) / prod(h_j L_jj)
// where r = sqrt(W) (y - offset - X m). Evaluating the residual avoids
// subtracting nearly equal prior and fitted quadratic forms.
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

// Log likelihood with location coefficients integrated out, conditional
// on a specified indicator vector. This is a joint Gaussian density:
// retain the determinant of the sampling precision when it changes,
// omitting only -n/2 log(2*pi). Prior odds of the indicators and priors
// of candidate scale parameters are external to this likelihood.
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

// The collapsed log likelihood is quadratic in a slope b that adds b*z to the
// offset. With C the covariance after integrating the included coefficients
// and r the residual at the current offset, return z' C^-1 r and z' C^-1 z.
struct GaussianSlope { double score, information; };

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

// Each Bernoulli conditional integrates *all* location coefficients,
// including the coefficients of other groups. Restore all slab coordinates
// before returning to JAGS. Closed groups have zero physical contribution,
// while their dormant stochastic nodes are independent prior draws.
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

template<class RNG>
void gaussian_joint_update(const GaussianJointData& d, const double* inclusion,
                           int* gates, double* beta, RNG& rng) {
  GaussianJointWorkspace w;
  gaussian_joint_update(d, inclusion, gates, beta, rng, w);
}

} // namespace bt
#endif
