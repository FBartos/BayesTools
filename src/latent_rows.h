#ifndef BAYESTOOLS_LATENT_ROWS_H
#define BAYESTOOLS_LATENT_ROWS_H

#include "gaussian_reduced.h"
#include "log_gamma_mixture.h"
#include "polya_gamma.h"

// Regressions whose rows are Gaussian given latent variables, and group
// effects. Two Gaussian forms of a row are in use:
//   the form given its latent variables, which are drawn anew, and
//   the quadratic function closest to its log likelihood over the posterior,
//   which only proposes: the ratio to the likelihood is corrected exactly.
namespace bt {
namespace reduced {

// The rows of a weighted likelihood, stored with the plan whose numbers
// they determine. Read-only view of one JAGS constant:
//   header, plan, X by rows, y, offset, trials, and for each term its axes,
//   number of groups, first innovation, copies, rows of Z, group and first position
//   of each row, and for each earlier or equal term the block of S.
constexpr std::size_t kRows = 7;

enum class Family { kLogit = 1, kProbit, kNegBinomial, kPoisson, kStudent };

struct RowTerm {
  std::size_t axes, groups, first, copies;
  std::size_t loads() const { return axes/copies*(axes/copies + 1)/2; }
  const double *Z, *group, *start;
  std::vector<const double*> cell;   // -(x + 1) for a transposed block
};

struct Rows {
  std::size_t n, p, K, length;
  Family family;
  const double *plan, *X, *y, *offset, *trials;
  std::vector<RowTerm> terms;

  static std::size_t plan_length(const double* v, std::size_t available) {
    if (available < kRows || v[0] != kWeighted) throw std::domain_error("Invalid weighted likelihood.");
    return Plan::at(v, 5);
  }

  Rows(const double* v, std::size_t available) {
    length = plan_length(v, available);
    n = Plan::at(v, 1); p = Plan::at(v, 2); K = Plan::at(v, 3);
    if (Plan::at(v, 6) < 1 || Plan::at(v, 6) > 5) throw std::domain_error("Invalid likelihood.");
    family = static_cast<Family>(Plan::at(v, 6));
    const double *x = v + kRows, *end = v + available;
    auto take = [&](std::size_t count) {
      if (count > static_cast<std::size_t>(end - x)) throw std::domain_error("Invalid weighted likelihood.");
      const double* y = x;
      x += count;
      return y;
    };
    plan = take(length); X = take(n*p); y = take(n); offset = take(n); trials = take(n);
    for (std::size_t b = 0; b < Plan::at(v, 4); ++b) {
      RowTerm t;
      const double* h = take(4);
      t.axes = Plan::at(h, 0); t.groups = Plan::at(h, 1); t.first = Plan::at(h, 2); t.copies = Plan::at(h, 3);
      t.Z = take(n*t.axes); t.group = take(n); t.start = take(n);
      for (std::size_t a = 0; a <= b; ++a) t.cell.push_back(take(n));
      terms.push_back(std::move(t));
    }
    if (x != end) throw std::domain_error("Invalid weighted likelihood.");
  }
};

// See bt::reduced::weigh().
inline std::vector<double> weighted_rows(Built& built, std::size_t n, std::size_t p, Family family, const double* X, const double* y,
                                         const double* offset, const double* trials, const std::vector<Term>& terms) {
  auto count = [](std::size_t x) { return static_cast<double>(x); };
  auto& plan = built.plan;
  plan[0] = kWeighted;
  // Only the density of a t law has a factor 1/sd for each row.
  plan[1] = family == Family::kStudent ? count(n) : 0.0;
  plan.resize(plan.size() + p*(p + 1)/2 + p, 0.0);
  std::size_t K = 0, node = 0;
  for (const Term& t : terms) K += t.axes*t.groups;
  std::vector<double> v = {kWeighted, count(n), count(p), count(K), count(terms.size()), count(plan.size()),
                           static_cast<double>(static_cast<int>(family))};
  v.insert(v.end(), plan.begin(), plan.end());
  for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < p; ++j) v.push_back(X[i + n*j]);
  for (const double* x : {y, offset, trials}) v.insert(v.end(), x, x + n);
  std::vector<std::size_t> first;
  std::size_t innovation = 0;
  for (std::size_t b = 0; b < terms.size(); ++b) {
    const Term& t = terms[b];
    first.push_back(node);
    v.insert(v.end(), {count(t.axes), count(t.groups), count(innovation), count(t.copies)});
    for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < t.axes; ++j) v.push_back(t.Z[i + n*j]);
    for (std::size_t i = 0; i < n; ++i) v.push_back(t.group[i] - 1.0);
    for (std::size_t i = 0; i < n; ++i) v.push_back(count(built.start[built.rank[node + t.group[i] - 1]]));
    for (std::size_t a = 0; a <= b; ++a) for (std::size_t i = 0; i < n; ++i) {
      const std::size_t I = built.rank[node + t.group[i] - 1], J = built.rank[first[a] + terms[a].group[i] - 1];
      v.push_back(I < J ? -count(built.cell.at({J, I}) + 1) : count(built.cell.at({I, J})));
    }
    node += t.groups;
    innovation += t.axes*t.groups;
  }
  return v;
}

// The plan of exp(sum_i k_i x_i - w_i x_i^2/2) for the linear terms k. A t law
// has k = w y and the density exp(-sum_i w_i (y_i - x_i)^2/2).
// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Reduction of conditionally Gaussian rows
//'
//' Forms the cross-products for integrating group innovations and
//' drawing them in the joint sampler and in `bt_gaussian_ordinate()`.
//'
//' @section Model and estimand of a weighted Gaussian plan:
//' Given `linear` \eqn{=l} and `w` from `bt::reduced::RowLaw::draw()`
//' or a quadratic proposal, put \eqn{W=\mathrm{diag}(w)}, \eqn{v=X\beta+Zu}
//' and \eqn{\eta=o+v}. The columns of \eqn{Z} here include group indicators.
//' For unit scale the kernel is \eqn{\exp(l^\top\eta-\eta^\top W\eta/2)}.
//' For Student rows \eqn{l=Wy} and the required factor is
//' \deqn{(2\pi s^2)^{-n/2}\exp[-(y-\eta)^\top W(y-\eta)/(2s^2)].}
//' This keeps all terms depending on coefficients, loadings and scale given
//' the auxiliaries. The normal precision factor \eqn{\prod_i\sqrt{w_i}}
//' is constant in that update. The plan represents the quadratic before
//' averaging over \eqn{u=sAz} with \eqn{z\sim N(0,I)}.
//'
//' @section Derivation:
//' 1. Expand minus twice the log kernel in units of \eqn{s^2}. With
//'    `k` \eqn{=l-Wo} it is \eqn{v^\top Wv-2k^\top v+D}, where
//'    \deqn{D=-(l+k)^\top o+1_{\mathrm{Student}}l^\top y.}
//'    This is `constant` in `out[10]`. `weighted_rows` sets the sample
//'    count for the normalizing term to zero except for Student rows.
//' 2. Collect the coefficients of \eqn{\beta} and \eqn{u}:
//'    \deqn{G=X^\top WX,\quad c=X^\top k,\quad T=Z^\top[k,\ WX],\quad S=Z^\top WZ.}
//'    `t` supplies one row of the bracket. `cell` records whether to
//'    store the block transposed. Each cross term enters one triangle.
//'
//' @section What must not change:
//' Keep the offset in both the constant and the linear term. A working
//' response \eqn{l_i/w_i} would introduce a spurious square for count data.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-latent-rows.R`
//' * `maths/checks/row-identities.wl`
//'
//' @param d Row data and plan layout.
//' @param linear,w Linear terms and weights before offset adjustment.
//' @param out Storage for the reduction plan.
//' @return Fills the plan with the conditional quadratic and scale count.
//' @name bt::reduced::weigh
//' @noRd
inline void weigh(const Rows& d, const double* linear, const double* w, double* out) {
  std::copy(d.plan, d.plan + d.length, out);
  const Plan plan(out, d.length);
  const std::size_t p = d.p, columns = p + 1;
  double *T = out + (plan.T - out), *S = out + (plan.S - out), *G = out + (plan.G - out), *c = out + (plan.c - out);
  std::fill(T, T + d.K*columns, 0.0);
  std::fill(S, S + plan.cells, 0.0);
  std::fill(G, G + p*(p + 1)/2, 0.0);
  std::fill(c, c + p, 0.0);
  double constant = 0.0;
  std::vector<double> t(columns);
  for (std::size_t i = 0; i < d.n; ++i) {
    const double *x = d.X + i*p, o = d.offset[i], k = linear[i] - w[i]*o;
    constant -= (linear[i] + k)*o;
    if (d.family == Family::kStudent) constant += linear[i]*d.y[i];
    t[0] = k;
    for (std::size_t j = 0; j < p; ++j) t[j + 1] = w[i]*x[j];
    double* g = G;
    for (std::size_t j = 0; j < p; ++j) {
      const double a = t[j + 1];
      c[j] += k*x[j];
      if (a != 0.0) for (std::size_t h = 0; h <= j; ++h) g[h] += a*x[h];
      g += j + 1;
    }
    for (std::size_t b = 0; b < d.terms.size(); ++b) {
      const RowTerm& own = d.terms[b];
      const double* z = own.Z + i*own.axes;
      double* row = T + idx(own.start, i)*columns;
      for (std::size_t h = 0; h < own.axes; ++h, row += columns) {
        if (z[h] != 0.0) for (std::size_t j = 0; j < columns; ++j) row[j] += z[h]*t[j];
      }
      for (std::size_t a = 0; a <= b; ++a) {
        const RowTerm& other = d.terms[a];
        const double *y = other.Z + i*other.axes, at = own.cell[a][i];
        if (at >= 0.0) {
          double* s = S + static_cast<std::size_t>(at);
          for (std::size_t l = 0; l < other.axes; ++l) if (y[l] != 0.) for (std::size_t h = 0; h < own.axes; ++h)
            s[h + own.axes*l] += w[i]*z[h]*y[l];
        } else {
          double* s = S + static_cast<std::size_t>(-at - 1.0);
          for (std::size_t h = 0; h < own.axes; ++h) if (z[h] != 0.) for (std::size_t l = 0; l < other.axes; ++l)
            s[l + other.axes*h] += w[i]*z[h]*y[l];
        }
      }
    }
  }
  out[10] = constant;
}

// Linear predictor of every row given the innovations z, for loadings in
// units of sd.
// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Linear predictor given standard normal innovations
//'
//' Used by `.rows_code()` and by the latent sampler after drawing effects.
//'
//' @section Model and estimand of a realized predictor:
//' For independent \eqn{z_{bg}\sim N(0,I)} and loading factors \eqn{A_b},
//' let \eqn{u_{bg}=sA_b z_{bg}}. Return the conditional predictor
//' \deqn{\eta_i=o_i+X_i\beta+\sum_b Z_{ib}u_{b,g_b(i)}.}
//' Here `sd` is \eqn{s}, the Student scale in `bt_latent_gaussian()`
//' and one for its count and binomial models. `bt_rows()` supplies
//' the unit of each predictor separately.
//'
//' @section Derivation:
//' 1. `unpack_loadings` expands each triangular factor including copies.
//'    Multiplication gives covariance \eqn{s^2 A_b A_b^\top}. The input
//'    `z` indexes groups fastest within each axis.
//' 2. `u` stores the resulting effects by group. Select the group's
//'    axes and add their dot product with `Z` to the fixed predictor.
//'    With membership weights \eqn{M_{ig}}, the expanded design uses
//'    \eqn{Z_{ij}M_{ig}} and repeats the loading factor across groups.
//'
//' @section What must not change:
//' Apply the unit once, only to the random part. Preserve shared group indices.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-rows.R`
//' * `tests/testthat/test-latent-sampler.R`
//'
//' @param d Row designs, offsets and groups.
//' @param beta Fixed coefficients.
//' @param sd Unit of the loadings.
//' @param loadings Packed factors.
//' @param z Standard normal innovations.
//' @param eta Destination vector.
//' @return Writes one predictor per observation.
//' @name bt::reduced::linear_predictor
//' @noRd
inline void linear_predictor(const Rows& d, const double* beta, double sd, const double* loadings, const double* z,
                             std::vector<double>& eta) {
  Work w;
  unpack_loadings(Plan(d.plan, d.length), loadings, w);
  eta.assign(d.offset, d.offset + d.n);
  for (std::size_t i = 0; i < d.n; ++i) for (std::size_t j = 0; j < d.p; ++j) eta[i] += d.X[i*d.p + j]*beta[j];
  const double* A = w.A.data();
  std::vector<double> u;
  for (const RowTerm& t : d.terms) {
    const std::size_t q = t.axes, m = t.groups;
    u.assign(q*m, 0.0);
    for (std::size_t j = 0; j < q; ++j) for (std::size_t i = j; i < q; ++i) {
      const double a = sd*A[i + q*j];
      if (a != 0.0) for (std::size_t g = 0; g < m; ++g) u[i + q*g] += a*z[t.first + g + m*j];
    }
    for (std::size_t i = 0; i < d.n; ++i) {
      const double* own = u.data() + q*idx(t.group, i);
      for (std::size_t h = 0; h < q; ++h) eta[i] += t.Z[i*q + h]*own[h];
    }
    A += q*q;
  }
}

// Standard normal distribution function on the log scale, and its hazard
// See bt::reduced::row_log_likelihood().
inline double log_cdf(double x) {
  if (x > -30.) return std::log(.5*std::erfc(-x/std::sqrt(2.)));
  const double r = 1./(x*x);
  return -.5*x*x - std::log(-x) - .5*std::log(2.*polya::kPi) + std::log1p(-r*(1. - r*(3. - 15.*r)));
}
// See bt::reduced::row_slopes().
inline double hazard(double above) { return std::exp(-.5*above*above - .5*std::log(2.*polya::kPi) - log_cdf(-above)); }

// Sum of independent standard normal variables above a bound. Beyond 100
// variables one Gamma variable has the first three moments of their sum,
// which is exact in both limits of the bound.
// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Sum of truncated standard normals
//'
//' Supplies the probit update in `bt::reduced::RowLaw::draw()`.
//'
//' @section Model and estimand of the latent probit residual sum:
//' Given `count` \eqn{n} outcomes with one sign, draw the sum of
//' \eqn{n} independent standard normals restricted to \eqn{Z>b}
//' for `bound` \eqn{b}. Each has density \eqn{\varphi(z)/\Phi(-b)}
//' above the bound. The empty sum is zero.
//'
//' @section Derivation:
//' 1. Up to 100 terms, reject normals below the bound for \eqn{b<0.3}.
//'    Otherwise propose \eqn{b+\mathrm{Exp}(r)} with
//'    \eqn{r=(b+\sqrt{b^2+4})/2}. Dividing the target by the exponential
//'    density gives acceptance probability \eqn{\exp[-(z-r)^2/2]} after
//'    removing its maximum. Compare with an independent exponential.
//' 2. For larger sums, integration by parts gives mean `h`
//'    \eqn{=\varphi(b)/\Phi(-b)}, second moment \eqn{1+bh} and third
//'    moment \eqn{(b^2+2)h} per term. Hence the variance per term and
//'    skewness of the sum are
//'    \deqn{v=1+bh-h^2,\qquad \gamma=\frac{h(2h^2-3bh+b^2-1)}{\sqrt{nv^3}}.}
//' 3. A unit-rate gamma of shape \eqn{A} has skewness \eqn{2/\sqrt A}.
//'    Set `shape` \eqn{A=4/\gamma^2} and return \eqn{nh+\sqrt{nv}\,z}
//'    using the standardized gamma, or a standard normal for \eqn{A\ge10^8}.
//'
//' @section What must not change:
//' The large-sum approximation applies separately to successes and failures.
//' It does not reproduce the full truncated law.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-latent-rows.R`
//'
//' @param count Number of terms.
//' @param bound Lower truncation point.
//' @param rng Random generator.
//' @return Residual sum before adding the predictor.
//' @name bt::reduced::truncated_sum
//' @noRd
template<class RNG>
double truncated_sum(double count, double bound, RNG& rng) {
  if (count > 100.) {
    const double h = hazard(bound), variance = 1. + bound*h - h*h;
    const double skewness = h*(2.*h*h - 3.*bound*h + bound*bound - 1.)/std::sqrt(count*variance*variance*variance);
    const double shape = 4./(skewness*skewness);
    const double z = shape < 1e8 ? (polya::gamma(shape, rng) - shape)/std::sqrt(shape) : rng.normal();
    return count*h + std::sqrt(count*variance)*z;
  }
  double sum = 0.;
  const double rate = .5*(bound + std::sqrt(bound*bound + 4.));
  for (int i = 0; i < static_cast<int>(count); ++i) {
    double z;
    if (bound < .3) {
      do { z = rng.normal(); } while (z < bound);
    } else {
      do { z = bound + rng.exponential()/rate; } while (2.*rng.exponential() < (z - rate)*(z - rate));
    }
    sum += z;
  }
  return sum;
}

// The family of all rows given its shape parameter: the dispersion of
// negative binomial counts or the degrees of freedom of the t law
struct Shape {
  double value, log;
  explicit Shape(double x) : value(x), log(std::log(x)) {}
};

// Log likelihood of a row at the linear predictor x, for a t law with the
// scale sd. The terms without x are left out.
// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Observation likelihood in one linear predictor
//'
//' Supplies the shape and proposal calculations and `bt::reduced::GroupQuadrature::integrate()`.
//'
//' @section Model and estimand of the predictor-dependent score:
//' Given predictor `x`, `bt_latent_gaussian()` has independent binomial
//' rows with `trials` \eqn{n} and probability logistic or normal CDF at
//' \eqn{x}, Poisson or negative binomial rows of mean \eqn{e^x}, or
//' Student rows of location \eqn{x} and scale `sd` \eqn{s}. Let `shape`
//' \eqn{a} be negative binomial size or Student degrees of freedom.
//' Split the log density as \eqn{C+B+\ell(x)}. Return \eqn{\ell}.
//' `row_constant` supplies data terms \eqn{C} and `row_shape` the
//' remaining terms \eqn{B}, zero unless given below.
//'
//' @section Derivation:
//' 1. Binomial rows have \eqn{C=\log\binom{n}{y}}. In
//'    \eqn{y\log p+(n-y)\log(1-p)}, substitute
//'    \eqn{p=e^x/(1+e^x)} or \eqn{p=\Phi(x)}:
//'    \deqn{\ell_{\rm logit}=(y-n/2)x-n[|x|/2+\log(1+e^{-|x|})],}
//'    \deqn{\ell_{\rm probit}=y\log\Phi(x)+(n-y)\log\Phi(-x).}
//'    `log_cdf` uses the complementary error function. For \eqn{x\le-30},
//'    integration by parts in the normal tail gives
//'    \eqn{\Phi(x)\simeq\varphi(x)(1-r+3r^2-15r^3)/(-x)}, \eqn{r=x^{-2}}.
//' 2. Counts have \eqn{C=-\log(y!)}. Poisson gives \eqn{\ell=yx-e^x}.
//'    The negative binomial has variance \eqn{e^x+e^{2x}/a}. Writing the
//'    odds as \eqn{e^z=e^x/a} gives
//'    \deqn{B=R(a,y),\qquad \ell=yz-(y+a)\log(1+e^z).}
//'    `log_rising` evaluates \eqn{R(a,y)=\log\Gamma(a+y)-\log\Gamma(a)}
//'    as in `bt::rows::log_density()`.
//' 3. Student standardization gives `z` \eqn{=(y-x)/s} and Jacobian
//'    \eqn{1/s}. Splitting the normalized density gives
//'    \deqn{C=-\tfrac12\log\pi,\quad B=R(a/2,1/2)-\tfrac12\log a-\log s,\quad \ell=-\tfrac{a+1}{2}\log(1+z^2/a).}
//' 4. `log_likelihood` sums \eqn{\ell} at `base` plus `scale` times
//'    `part`, or at `base` alone for an empty `part`.
//'
//' @section What must not change:
//' Omit \eqn{B} only when it cancels. Restore both terms for group scores.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-latent-rows.R`
//' * `tests/testthat/test-group-loglik.R`
//'
//' @param family Row law.
//' @param y,trials Response and binomial size.
//' @param x Linear predictor including effects.
//' @param sd Student scale.
//' @param shape Common size or degrees of freedom.
//' @return Log likelihood up to terms independent of the predictor.
//' @name bt::reduced::row_log_likelihood
//' @noRd
inline double row_log_likelihood(Family family, double y, double trials, double x, double sd, const Shape& shape) {
  switch (family) {
  case Family::kLogit:
    return (y - .5*trials)*x - trials*(.5*std::abs(x) + std::log1p(std::exp(-std::abs(x))));
  case Family::kProbit:
    return (y > 0. ? y*log_cdf(x) : 0.) + (trials > y ? (trials - y)*log_cdf(-x) : 0.);
  case Family::kNegBinomial: {
    const double z = x - shape.log, size = y + shape.value;
    return y*z - size*(std::max(z, 0.) + std::log1p(std::exp(-std::abs(z))));
  }
  case Family::kPoisson:
    return y*x - std::exp(x);
  case Family::kStudent: {
    const double z = (y - x)/sd;
    return -.5*(shape.value + 1.)*std::log1p(z*z/shape.value);
  }
  }
  throw std::domain_error("Invalid likelihood.");
}

// Log likelihood of all rows at the predictor base + scale part
// See bt::reduced::row_log_likelihood().
inline double log_likelihood(const Rows& d, const std::vector<double>& base, const std::vector<double>& part, double scale,
                             double sd, const Shape& shape) {
  double sum = 0.;
  for (std::size_t i = 0; i < d.n; ++i) {
    sum += row_log_likelihood(d.family, d.y[i], d.trials[i], part.empty() ? base[i] : base[i] + scale*part[i], sd, shape);
  }
  return sum;
}

// log Gamma(a + y) - log Gamma(a) without the rounding error of two large terms
// See bt::reduced::row_log_likelihood().
inline double log_rising(double a, double y) {
  if (a < 1000.) return std::lgamma(a + y) - std::lgamma(a);
  return (a + y - .5)*std::log1p(y/a) + y*(std::log(a) - 1.) + (1./(a + y) - 1./a)/12.;
}

// Log likelihood of the shape parameter given the linear predictor. A row adds
// a multiple of log(1 + x/shape), where x is its mean or its squared
// standardized residual. Rows with the same count have the same multiple, so
// that the logarithm of a product serves several rows.
class ShapeProfile {
  struct Count { double y; std::size_t end; };
  static constexpr std::size_t kBlock = 8;
  Family family_ = Family::kPoisson;
  std::vector<Count> counts_;
  std::vector<std::size_t> order_;
  std::vector<double> x_;
  double total_ = 0., constant_ = 0., largest_ = 0., sum_[3], weighted_[3];

  // The sum of log(1 + rate*x) over some rows
  // See bt::reduced::ShapeProfile::operator().
  double logs(std::size_t i, std::size_t end, double rate) const {
    double sum = 0.;
    if (largest_*rate > 1e30) {
      for (; i < end; ++i) sum += std::log1p(x_[i]*rate);
      return sum;
    }
    for (; i + kBlock <= end; i += kBlock) {
      double a = 1., b = 1.;
      for (std::size_t j = i; j < i + kBlock; j += 2) { a *= 1. + x_[j]*rate; b *= 1. + x_[j + 1]*rate; }
      sum += std::log(a*b);
    }
    double a = 1.;
    for (; i < end; ++i) a *= 1. + x_[i]*rate;
    return sum + std::log(a);
  }

public:
  bool empty() const { return order_.empty(); }

  explicit ShapeProfile() = default;
  // See bt::reduced::ShapeProfile::operator().
  explicit ShapeProfile(const Rows& d) : family_(d.family), order_(d.n), x_(d.n) {
    if (family_ != Family::kNegBinomial && family_ != Family::kStudent) throw std::domain_error("This likelihood has no shape.");
    for (std::size_t i = 0; i < d.n; ++i) order_[i] = i;
    if (family_ == Family::kStudent) {
      counts_.push_back({0., d.n});
      return;
    }
    std::sort(order_.begin(), order_.end(), [&](std::size_t a, std::size_t b) { return d.y[a] < d.y[b]; });
    for (std::size_t i = 0; i < d.n; ++i) {
      const double y = d.y[order_[i]];
      if (counts_.empty() || counts_.back().y != y) counts_.push_back({y, i});
      counts_.back().end = i + 1;
      total_ += y;
    }
  }

  // See bt::reduced::ShapeProfile::operator().
  void load(const Rows& d, const double* eta, double sd) {
    constant_ = largest_ = 0.;
    for (int k = 0; k < 3; ++k) sum_[k] = weighted_[k] = 0.;
    for (std::size_t j = 0; j < order_.size(); ++j) {
      const std::size_t i = order_[j];
      const double y = d.y[i], z = family_ == Family::kStudent ? (y - eta[i])/sd : 0., x = family_ == Family::kStudent ? z*z : std::exp(eta[i]);
      if (family_ == Family::kNegBinomial) constant_ += y*eta[i];
      x_[j] = x;
      largest_ = std::max(largest_, x);
      double power = x;
      for (int k = 0; k < 3; ++k, power *= x) { sum_[k] += power; weighted_[k] += y*power; }
    }
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
  // BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
  // same quantities.
  //' Conditional likelihood of size or degrees of freedom
  //'
  //' Used in shape updates and by `bt_shape_ordinate()`.
  //'
  //' @section Model and estimand of the shape profile:
  //' Condition on all predictors \eqn{\eta_i}, including effects, and scale
  //' \eqn{s}. For negative binomial size or Student degrees of freedom
  //' \eqn{a>0}, return the sum of the marginal row log likelihoods up to
  //' terms independent of \eqn{a}. Auxiliary variables are integrated out.
  //' The conditional shape density is proportional to the prior times
  //' the exponential of this sum.
  //'
  //' @section Derivation:
  //' 1. From `bt::reduced::row_log_likelihood()`, retain the gamma ratios
  //'    \eqn{R} and expand the negative binomial log odds. `load` stores
  //'    \eqn{x_i=e^{\eta_i}} for counts and \eqn{x_i=[(y_i-\eta_i)/s]^2}
  //'    for Student rows. The two profiles are
  //'    \deqn{\sum_i[y_i\eta_i-y_i\log a+R(a,y_i)-(a+y_i)\log(1+x_i/a)],}
  //'    \deqn{\sum_i[R(a/2,1/2)-\tfrac12\log a-\tfrac{a+1}{2}\log(1+x_i/a)].}
  //' 2. `constant_` and `total_` store the sums of \eqn{y_i\eta_i} and
  //'    \eqn{y_i} for counts. Group equal counts to reuse gamma ratios.
  //'    `logs` sums log factors by taking the log of short products.
  //' 3. If all \eqn{x_i/a<10^{-4}}, approximate \eqn{a\log(1+x_i/a)}
  //'    by \eqn{x_i-x_i^2/(2a)+x_i^3/(3a^2)}. `sum_` and `weighted_`
  //'    hold the three power sums without and with weights \eqn{y_i}.
  //'
  //' @section What must not change:
  //' Shape-dependent normalization survives even when the predictor is fixed.
  //' Prior and coordinate Jacobian belong to the caller.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-latent-rows.R`
  //' * `tests/testthat/test-shape-ordinate.R`
  //'
  //' @param shape Positive size or degrees of freedom.
  //' @return Log profile at this shape.
  //' @name bt::reduced::ShapeProfile::operator
  //' @noRd
  double operator()(double shape) const {
    const bool student = family_ == Family::kStudent;
    const double rate = 1./shape, log_value = std::log(shape);
    double value = constant_ - total_*log_value;
    std::size_t begin = 0;
    for (const Count& c : counts_) {
      const double rows = static_cast<double>(c.end - begin);
      if (student) value += rows*(log_rising(.5*shape, .5) - .5*log_value); else if (c.y > 0.) value += rows*log_rising(shape, c.y);
      begin = c.end;
    }
    // A shape far above all x needs the series of the logarithm.
    if (largest_*rate < 1e-4) {
      const auto series = [&](const double* s) { return s[0] - rate*(.5*s[1] - rate*s[2]/3.); };
      return value - (student ? .5*(1. + rate)*series(sum_) : series(sum_) + rate*series(weighted_));
    }
    begin = 0;
    for (const Count& c : counts_) {
      value -= (student ? .5*(shape + 1.) : c.y + shape)*logs(begin, c.end, rate);
      begin = c.end;
    }
    return value;
  }
};

// The largest value of that log likelihood
// See bt::reduced::row_slopes().
inline double row_maximum(Family family, double y, double trials, const Shape& shape) {
  if (family == Family::kPoisson) return y > 0. ? y*std::log(y) - y : 0.;
  const double rest = family == Family::kNegBinomial ? shape.value : trials - y;
  return (y > 0. ? -y*std::log1p(rest/y) : 0.) - (rest > 0. ? rest*std::log1p(y/rest) : 0.);
}

// First derivative and minus the second derivative of a log likelihood in x
// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Score and observed information of discrete rows
//'
//' Used by the adaptive group rule and the quadratic proposal.
//'
//' @section Model and estimand of the slope and curvature:
//' For the binomial and count laws of `bt_latent_gaussian()`, return
//' \eqn{(\ell'(x),-\ell''(x))} conditional on shape. `row_maximum`
//' supplies \eqn{\sup_x\ell(x)} on the scale of `bt::reduced::row_log_likelihood()`.
//'
//' @section Derivation:
//' 1. Logistic and negative binomial kernels have form
//'    \eqn{yz-b\log(1+e^z)} with \eqn{(z,b)=(x,n)} or
//'    \eqn{(x-\log a,y+a)}. Since \eqn{p'=p(1-p)} for logistic
//'    \eqn{p}, return \eqn{(y-bp,bp(1-p))}. For logit,
//'    \eqn{2p-1=\tanh(x/2)}.
//' 2. Probit uses `up` \eqn{u=\varphi(x)/\Phi(x)} and `down`
//'    \eqn{d=\varphi(x)/\Phi(-x)}. Differentiating those ratios gives
//'    \deqn{(yu-(n-y)d,\quad yu(u+x)+(n-y)d(d-x)).}
//' 3. For either binomial link or the negative binomial odds, the
//'    optimum has probability \eqn{y/b} with \eqn{b=n} for probit.
//'    With `rest` \eqn{r=b-y}, the supremum is
//'    \eqn{-y\log(1+r/y)-r\log(1+y/r)}, taking zero terms by limits.
//' 4. Differentiating \eqn{yx-e^x} gives \eqn{(y-e^x,e^x)} and
//'    supremum \eqn{y\log y-y}, zero at zero counts.
//'
//' @section What must not change:
//' The second component is minus the second derivative. Student rows use
//' a separate working curvature for group integration.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-latent-rows.R`
//' * `tests/testthat/test-group-loglik.R`
//'
//' @param family Discrete law.
//' @param y,trials Count and binomial size.
//' @param x Predictor.
//' @param shape Negative binomial size when applicable.
//' @return Score and observed information in predictor units.
//' @name bt::reduced::row_slopes
//' @noRd
inline std::pair<double, double> row_slopes(Family family, double y, double trials, double x, const Shape& shape) {
  switch (family) {
  case Family::kLogit: {
    const double a = std::exp(-std::abs(x));
    return {y - .5*trials - .5*trials*std::tanh(.5*x), trials*a/((1. + a)*(1. + a))};
  }
  case Family::kProbit: {
    const double up = hazard(-x), down = hazard(x);
    return {y*up - (trials - y)*down, y*up*(up + x) + (trials - y)*down*(down - x)};
  }
  case Family::kNegBinomial: {
    const double z = x - shape.log, a = std::exp(-std::abs(z)), size = y + shape.value;
    return {y - size*(z > 0. ? 1./(1. + a) : a/(1. + a)), size*a/((1. + a)*(1. + a))};
  }
  case Family::kPoisson:
    return {y - std::exp(x), std::exp(x)};
  default:
    throw std::logic_error("This likelihood has no quadratic approximation.");
  }
}

// The likelihood exp(y x - exp(x)) of a Poisson count is exp((y - m c) x) times
// that of m counts c with the log means x - log(m), for any c and m. The normal
// mixtures are accurate for a count near its mean, so that c follows the mean
// of a row and not its count, which the model may fit badly. With these limits
// of the log mean, the expected score of a row with one part has an error below
// 3e-4 SDs. The error grows with sqrt(m).
struct Counts {
  double from = 0., to = 0.;             // the values of x to cover
  double low = HUGE_VAL, high = -HUGE_VAL;   // the values covered
  double seen_low = HUGE_VAL, seen_high = -HUGE_VAL;   // in this window of the adaptation
  double last_low = HUGE_VAL, last_high = -HUGE_VAL;   // and in the last one
  double count = 0., parts = 1.;
  const log_gamma::Mixture* law = nullptr;

  // See bt::reduced::RowLaw::arrivals().
  static double lower(double c) { return c > 0. ? std::log(c) - (c < 6. ? 4. : 3.1)/std::sqrt(c + 1.) : -HUGE_VAL; }
  // See bt::reduced::RowLaw::arrivals().
  static double upper(double c) { return c > 0. ? std::log(c) + 2.5/std::sqrt(c + 1.) : std::log(7.); }
  // See bt::reduced::RowLaw::arrivals().
  static double margin(double x) { return 1./std::sqrt(std::exp(x) + 1.); }

  // The smallest count that covers x: it has the least informative latent
  // variables.
  // See bt::reduced::RowLaw::arrivals().
  static double smallest(double x) {
    if (x <= upper(0.)) return 0.;
    double below = 0., c = std::ceil(std::exp(x));
    while (c - below > 1.) {
      const double middle = std::floor(.5*(below + c));
      (upper(middle) >= x ? c : below) = middle;
    }
    return c;
  }
  // False if this needs more than 'most' parts
  // See bt::reduced::RowLaw::arrivals().
  bool cover(double first, double last, double most) {
    double c, m = 1.;
    for (;; ++m) {
      if (m > most) return false;
      c = smallest(last - std::log(m));
      if (first - std::log(m) >= lower(c)) break;
    }
    from = first; to = last; count = c; parts = m;
    low = lower(c) + std::log(m);
    high = upper(c) + std::log(m);
    return true;
  }
};

// The counts of all rows in one chain. Windows of the adaptation set them to
// the values of x in the last window. Its end covers the last two windows.
// Later they only extend to new values, so that they settle.
struct CountMemory {
  std::vector<Counts> rows;
  std::map<double, log_gamma::Mixture> laws;
  long draws = 0, next = 50;

  // See bt::reduced::RowLaw::arrivals().
  const log_gamma::Mixture* law(double count) {
    return count > 0. ? &laws.emplace(count, log_gamma::Mixture(count)).first->second : nullptr;
  }
  // See bt::reduced::RowLaw::arrivals().
  const Counts& at(std::size_t i, double x, bool adapt) {
    if (!(x < 36.)) throw std::runtime_error("The mean of a count is not representable.");
    Counts& own = rows[i];
    own.seen_low = std::min(own.seen_low, x);
    own.seen_high = std::max(own.seen_high, x);
    if (x < own.low || x > own.high) {
      const double space = Counts::margin(x);
      const bool first = adapt || own.low > own.high;
      own.cover(first ? x - space : std::min(own.from, x - space), first ? x + space : std::max(own.to, x + space), HUGE_VAL);
      own.law = law(own.count);
    }
    return own;
  }
  // The end of an iteration
  // See bt::reduced::RowLaw::arrivals().
  void close(bool adapt) {
    if (!adapt || ++draws < next) return;
    next *= 2;
    for (Counts& own : rows) {
      settle(own, own.seen_low, own.seen_high);
      own.last_low = own.seen_low;
      own.last_high = own.seen_high;
      own.seen_low = HUGE_VAL;
      own.seen_high = -HUGE_VAL;
    }
  }
  // The end of the adaptation
  // See bt::reduced::RowLaw::arrivals().
  void finish() {
    for (Counts& own : rows) settle(own, std::min(own.seen_low, own.last_low), std::max(own.seen_high, own.last_high));
  }

private:
  // See bt::reduced::RowLaw::arrivals().
  void settle(Counts& own, double first, double last) {
    if (first > last) return;
    const double space = .5*Counts::margin(last);
    if (own.cover(first - space, last + space, 100.)) own.law = law(own.count);
  }
};

// Independent draws of the latent variables of all rows given the linear
// predictor. They enter the Gaussian form of the likelihood by the weight w
// and the linear term k of each row.
//   Logit link: Polya-Gamma weights (Polson, Scott and Windle 2013).
//   Probit link: a sum of latent normal variables (Albert and Chib 1993).
//   Negative binomial counts: Polya-Gamma weights with the shape y + shape,
//     for the logit x - log(shape). They hold far more information than the
//     count when the shape is large. The count is then a Poisson count given
//     its Gamma distributed rate. The choice does not depend on x.
//   Poisson counts: the last arrival before time one and the first one after
//     it in a Poisson process, whose logarithms are linear in x with
//     log-gamma errors, and their components in normal mixtures. The process
//     has the counts above.
//   t law: the precision of each row.
class RowLaw {
  std::vector<int> terms_;
  log_gamma::Mixture gap_{0.};

  // Poisson count with the log mean x + rate
  // MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
  // BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
  // same quantities.
  //' Poisson process representation of a count
  //'
  //' Supplies the Poisson step of `bt::reduced::RowLaw::draw()`.
  //'
  //' @section Model and estimand of the arrival time update:
  //' For observed count \eqn{y} and log mean \eqn{x+r} (`rate` is
  //' \eqn{r}), target the conditional Gaussian coefficients of the
  //' Poisson kernel \eqn{\exp[y(x+r)-e^{x+r}]}. Use `parts` \eqn{m}
  //' independent processes of rate \eqn{\lambda=e^{x+r}/m}, each with
  //' artificial count `count` \eqn{c} by time one. The arrival errors
  //' are approximated by `bt::log_gamma::Mixture::draw()`.
  //'
  //' @section Derivation:
  //' 1. The product mass is \eqn{e^{-m\lambda}\lambda^{mc}/(c!)^m}.
  //'    Its ratio to the desired mass is
  //'    \eqn{y!\exp[(mc-y)(x+r)]/[m^{mc}(c!)^m]}. At fixed \eqn{r,m,c},
  //'    restore the slope by starting `k` at \eqn{y-mc}.
  //' 2. Before conditioning, the last time \eqn{T_c} and following gap
  //'    \eqn{D=T_{c+1}-T_c} are independent gamma variables of shapes
  //'    \eqn{c,1} and rate \eqn{\lambda}. Condition on
  //'    \eqn{T_c\le1<T_c+D}. The maximum of \eqn{c} uniforms gives
  //'    \eqn{T_c=U^{1/c}}. By memorylessness
  //'    \eqn{D=1-T_c+E/\lambda}, \eqn{E\sim\mathrm{Exp}(1)}.
  //'    For zero counts set \eqn{T_0=0} and use only the gap.
  //' 3. For each time or gap \eqn{t}, `value` \eqn{=-\log t} has error
  //'    \eqn{e=\mathrm{value}-x-\mathrm{shift}} with
  //'    `shift` \eqn{=r-\log m}. Given mixture component \eqn{j}, expand
  //'    \eqn{-p_j(\mathrm{value}-x-\mathrm{shift}-\mu_j)^2/2}.
  //'    Add precision \eqn{p_j} to `w` and
  //'    \eqn{p_j(\mathrm{value}-\mathrm{shift}-\mu_j)} to `k`.
  //' 4. `cover` tries increasing \eqn{m} and selects the smallest \eqn{c}
  //'    whose upper limit covers the high log mean minus \eqn{\log m},
  //'    then checks the lower limit. For positive counts the interval is
  //'    \deqn{\log c+[-d,2.5]/\sqrt{c+1},\qquad d=4\ (c<6),\quad d=3.1\ (c\ge6).}
  //'    Zero covers log means through \eqn{\log 7}. `margin` adds space
  //'    on the scale \eqn{1/\sqrt{1+\exp(x+r)}}. `prepare` covers supplied
  //'    predictors using the conditional mean of \eqn{U} for mixed counts.
  //'    `at` covers the realized log mean. `settle` uses recent adaptation
  //'    windows with a limit of 100 parts. Later the range only expands.
  //'
  //' @section What must not change:
  //' Use the gap after the last arrival, including the time left until one.
  //' Keep the linear correction even when the observed and artificial
  //' counts differ greatly. The mixture score errors can accumulate across parts.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-latent-rows.R`
  //' * `tests/testthat/test-latent-sampler.R`
  //' * `maths/checks/row-identities.wl`
  //'
  //' @param own Artificial count, parts and mixture.
  //' @param y,x Observed count and predictor.
  //' @param rate Log multiplicative rate.
  //' @param w,k Output coefficients.
  //' @param rng Random generator.
  //' @return Writes the combined precision and linear term.
  //' @name bt::reduced::RowLaw::arrivals
  //' @noRd
  template<class RNG>
  void arrivals(const Counts& own, double y, double x, double rate, double& w, double& k, RNG& rng) const {
    const double mean = std::exp(x + rate)/own.parts;
    if (!(mean > 0. && std::isfinite(mean))) throw std::runtime_error("The mean of a count is not representable.");
    const double shift = rate - std::log(own.parts);
    w = 0.;
    k = y - own.parts*own.count;
    const auto add = [&](const log_gamma::Mixture& law, double value) {
      const int j = law.draw(value - x - shift, rng);
      w += law.precision[j];
      k += law.precision[j]*(value - shift - law.mean[j]);
    };
    for (double part = 0.; part < own.parts; ++part) {
      double rest = 1.;
      if (own.law) {
        const double last = std::log(rng.uniform())/own.count;
        rest = -std::expm1(last);
        add(*own.law, -last);
      }
      add(gap_, -std::log(rest + rng.exponential()/mean));
    }
  }
  // See bt::reduced::RowLaw::draw().
  static bool by_rate(double y, const Shape& shape) { return shape.value > 4.*std::max(y, 1.); }

public:
  // See bt::reduced::RowLaw::draw().
  explicit RowLaw(const Rows& d) {
    if (d.family == Family::kLogit) for (std::size_t i = 0; i < d.n; ++i) terms_.push_back(polya::terms(d.trials[i]));
  }

  // Covers the predictors 'eta' before any draw, so that one choice of the
  // counts serves draws of different predictors.
  // See bt::reduced::RowLaw::arrivals().
  void prepare(const Rows& d, const double* eta, const Shape& shape, CountMemory& memory) const {
    if (d.family != Family::kPoisson && d.family != Family::kNegBinomial) return;
    memory.rows.resize(d.n);
    for (std::size_t i = 0; i < d.n; ++i) {
      const double x = eta[i], y = d.y[i];
      if (!std::isfinite(x)) throw std::runtime_error("The linear predictor is not representable.");
      if (d.family == Family::kPoisson) memory.at(i, x, false);
      else if (by_rate(y, shape)) memory.at(i, x + std::log((y + shape.value)/(shape.value + std::exp(x))), false);
    }
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
  // BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
  // same quantities.
  //' Gaussian augmentation given a predictor
  //'
  //' Refreshes the latent rows of `bt_latent_gaussian()` for joint sampling
  //' and conditional ordinates.
  //'
  //' @section Model and estimand of the auxiliary update:
  //' Given responses, current predictors `eta` \eqn{x}, scale `sd` \eqn{s}
  //' and shape \eqn{a}, sample independent row auxiliaries from their
  //' conditional laws. For each discrete row the complete likelihood as
  //' a function of a candidate predictor \eqn{v} is proportional to
  //' \eqn{\exp(kv-wv^2/2)}. Student rows use
  //' \eqn{s^{-1}\exp[-w(y-v)^2/(2s^2)]}. Exact conditional simulation
  //' followed by a draw from the conditional Gaussian model preserves
  //' the joint posterior by factorization into marginal and conditional
  //' laws. The approximations below affect the auxiliary draw.
  //'
  //' @section Derivation:
  //' 1. Logit with `trials` \eqn{n} uses the identity in `bt::polya::draw()`.
  //'    Thus \eqn{w\mid x\sim\mathrm{PG}(n,x)} and \eqn{k=y-n/2}.
  //' 2. In probit regression each trial observes the sign of a
  //'    \eqn{N(x,1)} response (Albert and Chib, 1993). Expanding the sum of
  //'    squared errors gives \eqn{w=n} and the sum of responses
  //'    \deqn{k=nx+T(y,-x)-T(n-y,x),}
  //'    where \eqn{T} is `bt::reduced::truncated_sum()`. Reflect failures
  //'    before truncation. Large sums use moment matching.
  //' 3. For negative binomial counts use log odds \eqn{x-\log a} with
  //'    \eqn{b=y+a}. Expanding the shifted square gives
  //'    \deqn{w\mid x\sim\mathrm{PG}(b,x-\log a),\qquad k=(y-a)/2+w\log a.}
  //'    `by_rate` instead uses a Poisson mixture when \eqn{a>4\max(y,1)}.
  //'    With gamma parameters shape and rate, take
  //'    \eqn{U\sim\Gamma(a,a)}, \eqn{Y\mid U\sim\mathrm{Pois}(Ue^x)}.
  //'    The joint kernel in \eqn{U} is
  //'    \eqn{U^{a+y-1}\exp[-(a+e^x)U]}, giving the same negative binomial
  //'    on integration. Draw \eqn{U\mid y,x\sim\Gamma(a+y,a+e^x)}.
  //' 4. Call `bt::reduced::RowLaw::arrivals()` with `rate` \eqn{=\log U}
  //'    for that mixture or zero for Poisson rows. This step uses normal
  //'    mixtures. The Polya-Gamma step also has approximate branches.
  //' 5. For Student errors let \eqn{w\sim\Gamma(a/2,a/2)} and
  //'    \eqn{Y\mid w\sim N(x,s^2/w)}. Multiplication adds a factor
  //'    \eqn{\sqrt w\exp[-wz^2/2]} with \eqn{z=(y-x)/s}. Hence
  //'    \deqn{w\mid y,x\sim\Gamma((a+1)/2,(a+z^2)/2),\qquad k=wy.}
  //'    `gamma` has rate one, so divide its draw by the conditional rate.
  //'
  //' @section What must not change:
  //' Refresh after a shape change. Student weights here are relative
  //' precisions. `bt::reduced::weigh()` keeps the scale separate.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-latent-rows.R`
  //' * `tests/testthat/test-latent-sampler.R`
  //' * `maths/checks/row-identities.wl`
  //'
  //' @param d Row data.
  //' @param eta Current predictors with effects.
  //' @param sd Student scale.
  //' @param shape Negative binomial size or Student degrees of freedom.
  //' @param w,k Output weights and linear terms.
  //' @param rng Random generator.
  //' @param memory Per-chain Poisson count choices.
  //' @param adapt Whether to update adaptation windows.
  //' @return Writes one pair of coefficients per observation.
  //' @name bt::reduced::RowLaw::draw
  //' @noRd
  template<class RNG>
  void draw(const Rows& d, const double* eta, double sd, const Shape& shape, double* w, double* k, RNG& rng,
            CountMemory& memory, bool adapt) const {
    memory.rows.resize(d.n);
    for (std::size_t i = 0; i < d.n; ++i) {
      const double x = eta[i], y = d.y[i], trials = d.trials[i];
      if (!std::isfinite(x)) throw std::runtime_error("The linear predictor is not representable.");
      switch (d.family) {
      case Family::kLogit:
        w[i] = polya::draw(trials, x, terms_[i], rng);
        k[i] = y - .5*trials;
        break;
      case Family::kProbit:
        w[i] = trials;
        k[i] = trials*x + truncated_sum(y, -x, rng) - truncated_sum(trials - y, x, rng);
        break;
      case Family::kNegBinomial: {
        const double size = y + shape.value;
        if (by_rate(y, shape)) {
          const double rate = std::log(polya::gamma(size, rng)/(shape.value + std::exp(x)));
          arrivals(memory.at(i, x + rate, adapt), y, x, rate, w[i], k[i], rng);
          break;
        }
        w[i] = polya::draw(size, x - shape.log, polya::terms(size), rng);
        k[i] = .5*(y - shape.value) + w[i]*shape.log;
        break;
      }
      case Family::kPoisson:
        arrivals(memory.at(i, x, adapt), y, x, 0., w[i], k[i], rng);
        break;
      case Family::kStudent: {
        const double z = (y - x)/sd;
        w[i] = 2.*polya::gamma(.5*(shape.value + 1.), rng)/(shape.value + z*z);
        k[i] = w[i]*y;
        break;
      }
      }
    }
    memory.close(adapt);
  }
};

// The quadratic approximation k x - w x^2/2 of every row. For a normal
// posterior of x with E(x) = m, its least-squares fit has the curvature
// w = -E(l''(x)) and the slope g = k - w m = E(l'(x)). Its maximum exceeds the
// value at m by g^2/(2w), which is at most the mean distance of l(x) to its
// maximum if l is quadratic. The curvature is raised to that bound otherwise:
// a row without events far below zero would attract x without limit.
class Surrogate {
  std::vector<double> x_, first_, second_, gap_;
  double complete_ = 0.;
  long count_ = 0;

public:
  std::vector<double> k, w;
  double information = 1.;   // observed information relative to that given the latent variables

  bool ready() const { return !w.empty(); }
  long count() const { return count_; }

  // See bt::reduced::Surrogate::fit().
  void add(const Rows& d, const std::vector<double>& eta, const Shape& shape, const double* weight) {
    if (!count_) { x_.assign(d.n, 0.); first_ = second_ = gap_ = x_; complete_ = 0.; }
    ++count_;
    for (std::size_t i = 0; i < d.n; ++i) {
      const auto slope = row_slopes(d.family, d.y[i], d.trials[i], eta[i], shape);
      x_[i] += eta[i];
      first_[i] += slope.first;
      second_[i] += slope.second;
      gap_[i] += row_maximum(d.family, d.y[i], d.trials[i], shape) - row_log_likelihood(d.family, d.y[i], d.trials[i], eta[i], 1., shape);
      complete_ += weight[i];
    }
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
  // BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
  // same quantities.
  //' Quadratic proposal and likelihood correction
  //'
  //' The joint sampler uses this fit for discrete `bt_latent_gaussian()` rows.
  //'
  //' @section Model and estimand of the proposal correction:
  //' The posterior uses the true conditional likelihood
  //' \eqn{\exp[\sum_i\ell_i(x_i)]} of `bt::reduced::row_log_likelihood()`.
  //' A proposal reversible for the same prior times
  //' \eqn{\exp[\sum_i q_i(x_i)]}, \eqn{q_i(x)=k_i x-w_i x^2/2},
  //' needs the log correction \eqn{D(x')-D(x)} with
  //' \eqn{D(x)=\sum_i[\ell_i(x_i)-q_i(x_i)]}. This is the change in `excess`.
  //'
  //' @section Derivation:
  //' 1. Under a normal reference for one predictor with mean \eqn{m}
  //'    and variance \eqn{v}, regress the log likelihood on a constant,
  //'    \eqn{x-m} and \eqn{(x-m)^2-v}. Integration by parts gives
  //'    \eqn{E[(x-m)\ell]=vE[\ell']} and
  //'    \eqn{E[((x-m)^2-v)\ell]=v^2E[\ell'']}.
  //'    The basis variances are \eqn{v,2v^2}, giving
  //'    \eqn{k-wm=E[\ell']} and \eqn{w=-E[\ell'']}.
  //' 2. `add` accumulates window means after division by `count_`:
  //'    predictor \eqn{m}, score \eqn{g}, information \eqn{h} and gap
  //'    \eqn{d=\overline{\sup\ell-\ell(x)}}. The gain to the quadratic
  //'    maximum is \eqn{g^2/(2w)}. For \eqn{d>0} limit it to \eqn{d}:
  //'    \deqn{w=\max(h,g^2/(2d)),\qquad k=g+wm.}
  //'    Otherwise use \eqn{w=h}. `information` caps the ratio of summed
  //'    observed to complete information at one before the curvature adjustment.
  //' 3. Detailed balance for the proposal cancels its prior and quadratic
  //'    factors in the Metropolis ratio, leaving the difference of `excess`.
  //'
  //' @section What must not change:
  //' Only the proposal uses the fitted curvature. Correct with the original
  //' row law at the same shape on both sides.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-latent-sampler.R`
  //'
  //' @param d Rows accumulated during adaptation.
  //' @return Updates `k`, `w` and `information` and resets the window count.
  //' @name bt::reduced::Surrogate::fit
  //' @noRd
  void fit(const Rows& d) {
    k.resize(d.n);
    w.resize(d.n);
    double total = 0.;
    for (std::size_t i = 0; i < d.n; ++i) {
      w[i] = second_[i]/count_;
      if (gap_[i] > 0.) w[i] = std::max(w[i], .5*first_[i]*(first_[i]/gap_[i])/count_);
      k[i] = (first_[i] + w[i]*x_[i])/count_;
      total += second_[i];
    }
    information = std::min(1., total/complete_);
    count_ = 0;
  }
  // Log ratio of the likelihood to the approximation.
  // See bt::reduced::Surrogate::fit().
  double excess(const Rows& d, const std::vector<double>& eta, const Shape& shape) const {
    double sum = 0.;
    for (std::size_t i = 0; i < d.n; ++i) {
      const double x = eta[i];
      sum += row_log_likelihood(d.family, d.y[i], d.trials[i], x, 1., shape) - k[i]*x + .5*w[i]*x*x;
    }
    return sum;
  }
};

} // namespace reduced
} // namespace bt
#endif
