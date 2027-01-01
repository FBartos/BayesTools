#ifndef BAYESTOOLS_ROW_UPDATES_H
#define BAYESTOOLS_ROW_UPDATES_H

#include "latent_rows.h"
#include "row_families.h"

#include <numeric>

// Updates of the linear predictor of one parameter of a likelihood given the
// predictors of all others. The standard normal innovations z of its group
// effects are a part of the state.
namespace bt {
namespace rows {

using Vec = std::vector<double>;

// Signed sums of the three contributions in `Conditional::sum()`.
struct Totals {
  double value = 0., spread = 0., square = 0.;
  void add(const Totals& x, double sign = 1.) {
    value += sign*x.value;
    spread += sign*x.spread;
    square += sign*x.square;
  }
};

// See `Conditional::sum()` for the likelihood and `Conditional::gaussian_rows()` for augmentation.
class Conditional {
  const Data& d_;
  std::size_t j_;
  mutable Vec eta_;
  Vec square_;                 // size r^2/s^2 of an SD with an average
  double weight_ = 0.;
  mutable double gain_ = 1.;   // S/N

public:
  // Cache the fixed residuals and total weight for `Conditional::sum()`.
  Conditional(const Data& d, std::size_t j, Vec eta, double log_average = 0.) : d_(d), j_(j), eta_(std::move(eta)) {
    if (eta_.size() != d.n*d.m || j >= d.m) throw std::domain_error("Supply one predictor per parameter and row.");
    if (!averaged()) return;
    square_.resize(d.n);
    const double sd = std::exp(log_average);
    for (std::size_t i = 0; i < d.n; ++i) {
      const double z = (d.y[i] - eta_[i*d.m])/sd;
      square_[i] = d.size[i]*z*z;
      weight_ += d.size[i];
    }
  }
  std::size_t rows() const { return d_.n; }
  bool averaged() const { return d_.averaged(j_); }
  // A parameter with one value for all rows
  void set(std::size_t j, double value) { for (std::size_t i = 0; i < d_.n; ++i) eta_[i*d_.m + j] = value; }
  // A change of a predictor in all rows
  void shift(std::size_t j, double value) { for (std::size_t i = 0; i < d_.n; ++i) eta_[i*d_.m + j] += value; }
  double get(std::size_t j) const { return eta_[j]; }

  // One contribution to `Conditional::sum()`.
  Totals part(std::size_t i, double x) const {
    Totals out;
    if (averaged()) {
      const double variance = std::exp(2.*x);
      out.value = -x;
      out.spread = d_.size[i]*variance;
      out.square = square_[i]/variance;
    } else {
      out.value = (*this)(i, x);
    }
    return out;
  }
  // Accumulate the three terms of `Conditional::sum()`.
  Totals totals(const Vec& x) const {
    Totals out;
    for (std::size_t i = 0; i < d_.n; ++i) out.add(part(i, x[i]));
    return out;
  }
  // Difference of `Conditional::sum()` from signed increments.
  double change(const Totals& at, const Totals& by) const {
    if (!averaged()) return by.value;
    const double value = by.value + .5*static_cast<double>(d_.n)*std::log1p(by.spread/at.spread) -
      .5*(by.spread*(at.square + by.square) + at.spread*by.square)/weight_;
    return std::isfinite(value) ? value : -HUGE_VAL;
  }
  // Plug-in gains for `Conditional::slopes()` as derived in `Conditional::sum()`.
  void center(const Vec& x) const { gain_ = totals(x).spread/weight_; }
  void maximize(const Vec& x) const { gain_ = static_cast<double>(d_.n)/std::max(totals(x).square, 1e-300); }

  // Row term of `Conditional::sum()` or its fixed-gain approximation.
  double operator()(std::size_t i, double x) const {
    if (averaged()) return -x - .5*gain_*square_[i]*std::exp(-2.*x);
    double* own = eta_.data() + i*d_.m;
    own[j_] = x;
    const double value = log_density(d_, i, own);
    return std::isnan(value) ? -HUGE_VAL : value;
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Likelihood of a single predictor
  //'
  //' `Conditional` holds the other parameters of `bt_rows()` fixed.
  //'
  //' @section Model and estimand of a predictor log likelihood:
  //' At candidate predictor `x` return the sum of the row log densities
  //' up to terms constant in `x`. For ordinary links replace column `j_`
  //' of `eta_` row by row in `bt::rows::log_density()`. With `average`
  //' the Gaussian scale predictor changes all variances together.
  //'
  //' @section Derivation:
  //' 1. Use `bt::rows::Data::gather()` with average \eqn{s}, size \eqn{d_i}
  //'    and residual \eqn{r_i}. Set `weight_` \eqn{N=\sum_i d_i} and
  //'    `square_` \eqn{a_i=d_i r_i^2/s^2}. `Totals` stores `value`,
  //'    `spread` and `square` respectively.
  //' \deqn{B=-\sum_i x_i,\quad S=\sum_i d_i e^{2x_i},\quad Q=\sum_i a_i e^{-2x_i}.}
  //' 2. Substitution of \eqn{\sigma_i=s e^{x_i}/\sqrt{S/N}} into the
  //'    Gaussian log density gives the following after dropping
  //'    \eqn{\sum_i\log(d_i/(2\pi))/2-n\log s}.
  //' \deqn{\ell(x)=B+\tfrac n2\log(S/N)-SQ/(2N).}
  //' 3. `change` uses `by` for increments from `at`. The log increment
  //'    uses \eqn{\log(1+\Delta S/S)} and the product increment uses
  //'    \eqn{\Delta S(Q+\Delta Q)+S\Delta Q}.
  //' 4. Only for proposals, freeze `gain_` at \eqn{G=S/N} (`center`) or
  //'    maximize \eqn{n\log G-GQ} in \eqn{G} (`maximize` gives \eqn{n/Q}
  //'    with a floor on the denominator). Then the row term is
  //'    \eqn{-x_i-q_i/2}, \eqn{q_i=Ga_i e^{-2x_i}}. `slopes` returns
  //'    \eqn{(q_i-1,2q_i)}, the slope and negative second derivative.
  //'    For ordinary links it uses central differences.
  //'
  //' @section What must not change:
  //' For normalized scales use the row count in the log term. Recompute
  //' the joint change even for one group. A common shift cancels.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-rows.R`
  //' * `tests/testthat/test-maths-row-gates.R`
  //' @noRd
  double sum(const Vec& x) const {
    if (averaged()) {
      const Totals at = totals(x);
      const double value = at.value + .5*static_cast<double>(d_.n)*std::log(at.spread/weight_) - .5*at.spread*at.square/weight_;
      return std::isfinite(value) ? value : -HUGE_VAL;
    }
    double sum = 0.;
    for (std::size_t i = 0; i < d_.n; ++i) sum += (*this)(i, x[i]);
    return sum;
  }

  // Proposal derivatives in `Conditional::sum()`.
  std::pair<double, double> slopes(std::size_t i, double x) const {
    if (averaged()) {
      const double q = gain_*square_[i]*std::exp(-2.*x);
      return std::isfinite(q) ? std::make_pair(q - 1., 2.*q) : std::make_pair(0., 0.);
    }
    const double h = 1e-3*unit(i), at = (*this)(i, x), up = (*this)(i, x + h), down = (*this)(i, x - h);
    const std::pair<double, double> out(.5*(up - down)/h, (2.*at - up - down)/(h*h));
    return std::isfinite(out.first) && std::isfinite(out.second) ? out : std::make_pair(0., 0.);
  }

  // Exact location kernels in `Conditional::gaussian_rows()`.
  bool gaussian() const { return j_ == 0 && (d_.law == Law::kGaussian || d_.law == Law::kStudent); }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Exact Gaussian block for location
  //'
  //' `gaussian_update` uses these coefficients before reducing the effects.
  //'
  //' @section Model and estimand of the conditional location block:
  //' Preserve the `.rows_code()` posterior of coefficients \eqn{\beta},
  //' innovations \eqn{z} and their prior parameters given the other predictors.
  //' For Gaussian or Student location write \eqn{x=o+X\beta+Vz}, where
  //' \eqn{V} includes the unit of the loadings. Given row precisions
  //' \eqn{W=\mathrm{diag}(w_i)}, the likelihood is \eqn{N(y;x,W^{-1})}.
  //'
  //' @section Derivation:
  //' 1. `bt_row_draws()` gives `w` and `k` \eqn{=Wy}. For Gaussian rows
  //'    \eqn{w_i=d_i/\sigma_i^2}. For Student rows draw the relative precision
  //'    given the current `x` (shape and rate) and divide by \eqn{\sigma_i^2}.
  //' \deqn{\lambda_i\mid x_i,y_i\sim\mathrm{Gamma}((\nu_i+1)/2,(\nu_i+[(y_i-x_i)/\sigma_i]^2)/2).}
  //' 2. For a normal prior block \eqn{\beta\sim N(m,P^{-1})} put
  //'    \eqn{D=[X,V]}, \eqn{H=\mathrm{diag}(P,I)+D^\top WD} and
  //'    \eqn{h=[(Pm)^\top,0]^\top+D^\top(k-Wo)}. Completing the square gives
  //'    \eqn{(\beta,z)\mid\cdots\sim N(H^{-1}h,H^{-1})}. Otherwise multiply
  //'    the specified prior by the same likelihood and innovation density.
  //' 3. `bt::reduced::reduce()` integrates \eqn{z}. Equivalently, with
  //'    \eqn{r=y-o-X\beta} and \eqn{M=I+V^\top WV}, the marginal score is
  //' \deqn{\ell=-\tfrac12[n\log(2\pi)-\log|W|+\log|M|+r^\top(W-WVM^{-1}V^\top W)r].}
  //' 4. After the marginal sweep, `gate_steps` weights each random gate
  //'    state by its graph prior times \eqn{e^\ell}. `draw_effects()` restores
  //'    \eqn{z\sim N(M^{-1}V^\top Wr,M^{-1})} at the final state. This
  //'    preserves the joint law. Discarding the precisions recovers Student rows.
  //'
  //' @section What must not change:
  //' With `average` \eqn{s}, `gaussian_update` sends \eqn{s^2(k,w)} to
  //' `bt::reduced::weigh()` with loadings in units of \eqn{s}. Retain
  //' the response square and \eqn{-n\log s} when changing that scale.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-rows.R`
  //' * `tests/testthat/test-maths-likelihood-kernels.R`
  //' * `tests/testthat/test-maths-row-gates.R`
  //' @noRd
  template<class RNG>
  void gaussian_rows(const Vec& x, Vec& k, Vec& w, RNG& rng) const {
    k.resize(d_.n);
    w.resize(d_.n);
    for (std::size_t i = 0; i < d_.n; ++i) {
      const double* own = eta_.data() + i*d_.m;
      const double sd = Positive(own[1], d_.link_of(1)).value;
      w[i] = d_.size[i]/(sd*sd);
      if (d_.law == Law::kStudent) {
        const double nu = Positive(own[2], d_.link_of(2)).value, z = (d_.y[i] - x[i])/sd;
        w[i] *= 2.*polya::gamma(.5*(nu + 1.), rng)/(nu + z*z);
      }
      k[i] = w[i]*d_.y[i];
      if (!std::isfinite(k[i]) || !std::isfinite(w[i])) throw std::runtime_error("The precision of a row is not representable.");
    }
  }

private:
  // Step unit for the finite differences in `Conditional::sum()`.
  double unit(std::size_t i) const {
    return j_ == 0 && (d_.law == Law::kGaussian || d_.law == Law::kStudent) ? Positive(eta_[i*d_.m + 1], d_.link_of(1)).value : 1.;
  }
};

// Frozen proposal and correction in `Approximation::excess()`.
class Approximation {
  Vec x_, first_, second_;
  long count_ = 0, next_ = 1, fits_ = 0;

public:
  Vec k, w;

  bool ready() const { return !w.empty(); }
  // Accumulate adaptation windows for `Approximation::fit()`.
  void add(const Conditional& target, const Vec& eta) {
    const std::size_t n = target.rows();
    if (target.averaged()) target.center(eta);
    if (!count_) {
      x_.assign(n, 0.);
      first_ = second_ = x_;
    }
    for (std::size_t i = 0; i < n; ++i) {
      const auto slope = target.slopes(i, eta[i]);
      x_[i] += eta[i];
      first_[i] += slope.first;
      second_[i] += slope.second;
    }
    // Short windows follow a distant chain to its region first.
    if (++count_ < next_) return;
    fit();
    next_ = ++fits_ < 5 ? 1 : fits_ < 15 ? 5 : fits_ == 15 ? 25 : 2*next_;
  }
  // Final window of `Approximation::fit()`.
  void finish() { if (count_ >= 20) fit(); }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Correction of a quadratic proposal
  //'
  //' `excess` gives the log weight used by `approximate_update`.
  //'
  //' @section Model and estimand of the corrected predictor sweep:
  //' Write \eqn{a} for the state, \eqn{p(a)} for its prior including
  //' innovations, and \eqn{x} for its predictor. Preserve
  //' \eqn{\pi(a)\propto p(a)e^{\ell(x)}} with `Conditional::sum()` giving
  //' \eqn{\ell}. `Approximation::fit()` supplies a frozen proposal score
  //' \eqn{F(x)=\sum_i(k_i x_i-w_i x_i^2/2)}.
  //'
  //' @section Derivation:
  //' 1. Ordinarily set \eqn{B=F}. For normalized log scales allow an
  //'    auxiliary shift \eqn{c}. With `pull` \eqn{R=\sum_i(k_i-w_i x_i)}
  //'    and `weight` \eqn{W=\sum_i w_i}, complete the square.
  //' \deqn{F(x+c)=F(x)+cR-Wc^2/2,\quad B(x)=\log\int e^{F(x+c)}dc=F(x)+R^2/(2W)+\tfrac12\log(2\pi/W).}
  //' 2. `linear` draws \eqn{c\mid x\sim N(R/W,1/W)} and returns
  //'    \eqn{k_i-w_i c}. Given this shift the sweep mixes forward and
  //'    reverse orders equally. Integrating out the shift thus gives a
  //'    proposal \eqn{K} reversible for \eqn{\tilde\pi(a)\propto p(a)e^{B(x)}}.
  //'    When effects are integrated, a fresh conditional draw after a
  //'    reversible marginal move restores joint reversibility.
  //' 3. For proposal \eqn{a'} with predictor \eqn{x'}, detailed balance gives
  //' \deqn{\frac{\pi(a')K(a',a)}{\pi(a)K(a,a')}=\frac{\pi(a')\tilde\pi(a)}{\pi(a)\tilde\pi(a')}=\exp\{[\ell-B](x')-[\ell-B](x)\}.}
  //'    Accept with this ratio capped at one. `excess` drops the constant
  //'    in \eqn{B}. The prior cancels even with a non-Gaussian coefficient.
  //'
  //' @section What must not change:
  //' Use the same fitted rows both ways. Correct against the integrated
  //' quadratic when `linear` draws a level.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-rows.R`
  //' * `tests/testthat/test-r2-sampler.R`
  //' * `tests/testthat/test-maths-row-gates.R`
  //' * `maths/checks/row-proposals.wl`
  //' @noRd
  double excess(const Conditional& target, const Vec& eta) const {
    double sum = target.sum(eta);
    for (std::size_t i = 0; i < eta.size(); ++i) sum -= (k[i] - .5*w[i]*eta[i])*eta[i];
    if (target.averaged()) {
      const double rest = pull(eta);
      sum -= .5*rest*rest/weight();
    }
    return sum;
  }
  // Precision of the shift in `Approximation::excess()`.
  double weight() const { return std::accumulate(w.begin(), w.end(), 0.); }
  // Linear term of that shift in `Approximation::excess()`.
  double pull(const Vec& eta) const {
    double sum = 0.;
    for (std::size_t i = 0; i < eta.size(); ++i) sum += k[i] - w[i]*eta[i];
    return sum;
  }
  // Draw the auxiliary shift of `Approximation::excess()`.
  template<class RNG>
  Vec linear(const Conditional& target, const Vec& eta, RNG& rng) const {
    if (!target.averaged()) return k;
    const double all = weight(), level = pull(eta)/all + rng.normal()/std::sqrt(all);
    Vec out = k;
    for (std::size_t i = 0; i < out.size(); ++i) out[i] -= w[i]*level;
    return out;
  }

private:
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Adaptation of the proposal rows
  //'
  //' `add` averages local information over one window.
  //'
  //' @section Model and estimand of the working quadratic:
  //' For the posterior in `Approximation::excess()` construct a concave
  //' quadratic in each predictor. Match the mean slope at the mean
  //' predictor, using the mean negative second derivative where possible.
  //'
  //' @section Derivation:
  //' 1. Divide `x_`, `first_` and `second_` by `count_` to obtain
  //'    \eqn{\bar x_i,g_i,h_i} from `Conditional::slopes()`.
  //' 2. `curvature` is \eqn{C=\sum_i\max(h_i,0)} and `square` is
  //'    \eqn{S=\sum_i g_i^2}. Reduce the squared slopes together by
  //'    `scale` \eqn{a=C/S} if \eqn{S>C}, otherwise use one.
  //' 3. Bound the curvature below and solve \eqn{k_i-w_i\bar x_i=g_i}.
  //' \deqn{w_i=\max(h_i,a g_i^2,10^{-8}),\qquad k_i=g_i+w_i\bar x_i.}
  //'
  //' @section What must not change:
  //' The gain at the quadratic maximum is \eqn{g_i^2/(2w_i)}. It can
  //' exceed one half when `scale` is below one. This fit shapes proposals
  //' only. Freeze it after adaptation.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-rows.R`
  //' * `tests/testthat/test-maths-row-gates.R`
  //' @noRd
  void fit() {
    const double count = static_cast<double>(count_);
    k.resize(x_.size());
    w.resize(x_.size());
    double curvature = 0., square = 0.;
    for (std::size_t i = 0; i < x_.size(); ++i) {
      curvature += std::max(second_[i]/count, 0.);
      square += (first_[i]/count)*(first_[i]/count);
    }
    const double scale = square > curvature ? curvature/square : 1.;
    for (std::size_t i = 0; i < x_.size(); ++i) {
      const double slope = first_[i]/count;
      w[i] = std::max({second_[i]/count, scale*slope*slope, 1e-8});
      k[i] = slope + w[i]*x_[i]/count;
    }
    count_ = 0;
  }
};

// Lower Cholesky factor for `Effects::update()` and `Effects::approximate()`.
inline bool factor(Vec& H, std::size_t q) {
  for (std::size_t j = 0; j < q; ++j) {
    for (std::size_t k = 0; k < j; ++k) for (std::size_t i = j; i < q; ++i) H[i + q*j] -= H[i + q*k]*H[j + q*k];
    if (!(H[j + q*j] > 0.)) return false;
    const double root = std::sqrt(H[j + q*j]);
    for (std::size_t i = j; i < q; ++i) H[i + q*j] /= root;
  }
  return true;
}
// Solve with the lower factor in `Effects::update()` and `Effects::approximate()`.
inline void forward(const Vec& L, std::size_t q, Vec& x) {
  for (std::size_t i = 0; i < q; ++i) {
    for (std::size_t k = 0; k < i; ++k) x[i] -= L[i + q*k]*x[k];
    x[i] /= L[i + q*i];
  }
}
// Solve with its transpose in `Effects::update()` and `Effects::approximate()`.
inline void backward(const Vec& L, std::size_t q, Vec& x) {
  for (std::size_t i = q; i-- > 0;) {
    for (std::size_t k = i + 1; k < q; ++k) x[i] -= L[k + q*i]*x[k];
    x[i] /= L[i + q*i];
  }
}

// Group contributions and posterior transitions for one predictor. See `Effects::update()`.
class Effects {
  // Group maps for `Effects::center()`, axes by column by group.
  struct Span { std::vector<std::size_t> columns; Vec map; };

  const reduced::Rows& rows_;
  std::vector<std::vector<std::size_t>> start_, order_;   // rows of each group, by term
  std::vector<Span> spans_;
  std::vector<Vec> ones_;                                 // map of a constant by term, see `Effects::level()`

public:
  explicit Effects(const reduced::Rows& rows) : rows_(rows) {
    for (const reduced::RowTerm& t : rows.terms) {
      std::vector<std::size_t> start(t.groups + 1, 0), order(rows.n);
      for (std::size_t i = 0; i < rows.n; ++i) ++start[reduced::idx(t.group, i) + 1];
      for (std::size_t g = 0; g < t.groups; ++g) start[g + 1] += start[g];
      std::vector<std::size_t> at(start.begin(), start.end() - 1);
      for (std::size_t i = 0; i < rows.n; ++i) order[at[reduced::idx(t.group, i)]++] = i;
      start_.push_back(std::move(start));
      order_.push_back(std::move(order));
      const std::size_t b = start_.size() - 1;
      spans_.push_back(span(b));
      Vec map(t.axes*t.groups, 0.);
      bool all = true;
      std::size_t one = 0;                                  // a column of ones, which needs no other axis
      for (; one < t.axes; ++one) {
        bool same = true;
        for (std::size_t i = 0; i < rows.n && same; ++i) same = t.Z[i*t.axes + one] == 1.;
        if (same) break;
      }
      for (std::size_t g = 0; g < t.groups && all; ++g) {
        const std::size_t count = start_[b][g + 1] - start_[b][g];
        if (one < t.axes) map[one + t.axes*g] = count > 0;
        else all = combine(b, g, Vec(count, 1.), map.data() + t.axes*g);
      }
      ones_.push_back(all ? map : Vec());
    }
  }

  bool spans(std::size_t b) const { return !spans_[b].columns.empty(); }

  // Translated innovation coordinates of `Effects::center()`.
  struct Centered {
    std::vector<std::size_t> columns;
    Vec W, t;
    // Precision of an intercept shift in `Effects::center()`.
    double slope() const {
      double sum = 0.;
      for (std::size_t g = 0; g < W.size(); g += axes*columns.size()) for (std::size_t a = 0; a < axes; ++a) sum += W[g + a]*W[g + a];
      return sum;
    }
    std::size_t axes = 0;
  };
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Moving coefficients at fixed group predictors
  //'
  //' A change of coordinates can separate some coefficients from the rows.
  //'
  //' @section Model and estimand of the centered coefficient step:
  //' Preserve the conditional law in `.rows_code()`. For one term with
  //' factor \eqn{A}, suppose the selected columns satisfy \eqn{X_{gC}=Z_g M_g}
  //' in every group. The predictor uses \eqn{\beta_C,z_g} only through
  //' \eqn{A z_g+M_g\beta_C}, with \eqn{z_g\sim N(0,I)} independently.
  //'
  //' @section Derivation:
  //' 1. `span` matches columns or uses `combine` to solve by pivoted
  //'    orthogonalization within groups. Solve \eqn{A W_g=M_g} on free
  //'    axes. Drop columns requiring a zero row and skip a term with a
  //'    zero pivot and nonzero entries to its left.
  //' 2. Hold `t` \eqn{t_g=z_g+W_g\beta_C} fixed. This translation has
  //'    unit Jacobian. `innovations` recovers \eqn{t_g-W_g\beta'_C}.
  //'    The normal log prior contributes \eqn{-\sum_g\|t_g-W_g\beta_C\|^2/2}
  //'    up to a constant.
  //' 3. For the proposal quadratic \eqn{\beta^\top h-\beta^\top P\beta/2}
  //'    at the old innovations, `condition` fixes the old \eqn{\beta_C}
  //'    in the row part. For remaining columns \eqn{D} subtract
  //'    \eqn{P_{DC}\beta_C} from \eqn{h_D}. Replace the other blocks by
  //' \deqn{P_{DC}=0,\quad P_{CC}=\sum_g W_g^\top W_g,\quad h_C=\sum_g W_g^\top t_g.}
  //'    Keep the coefficient prior and apply `Approximation::excess()`.
  //' 4. For ordinal location, adding \eqn{c} to all thresholds and
  //'    \eqn{cW_{g,1}} to innovations preserves the threshold differences
  //'    from the predictor when column one is an intercept. `threshold_steps`
  //'    slices the prior product along this translation. `slope` gives
  //'    \eqn{\sum_g\|W_{g,1}\|^2} for its width.
  //'
  //' @section What must not change:
  //' Require the span in every group. Keep innovations on inactive axes.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-rows.R`
  //' * `tests/testthat/test-r2-sampler.R`
  //' @noRd
  Centered center(std::size_t b, const Vec& A, const Vec& beta, const Vec& z) const {
    const reduced::RowTerm& term = rows_.terms[b];
    const std::size_t q = term.axes, all = spans_[b].columns.size();
    std::vector<char> free(q, 1);       // axes whose effects can absorb a change
    std::vector<char> tied(q, 0);       // or follow from those of other axes
    for (std::size_t a = 0; a < q; ++a) {
      free[a] = A[a*(q + 1)] != 0.;
      tied[a] = follows(A, q, a);
    }
    Centered out;
    if (std::any_of(tied.begin(), tied.end(), [](char x) { return x != 0; })) return out;
    std::vector<std::size_t> at;
    for (std::size_t c = 0; c < all; ++c) {
      bool open = true;
      for (std::size_t g = 0; g < term.groups; ++g) for (std::size_t a = 0; a < q; ++a) open = open && (free[a] || spans_[b].map[a + q*(c + all*g)] == 0.);
      if (open) { out.columns.push_back(spans_[b].columns[c]); at.push_back(c); }
    }
    const std::size_t p = at.size();
    out.axes = q;
    out.W.assign(q*p*term.groups, 0.);
    out.t.assign(q*term.groups, 0.);
    for (std::size_t g = 0; g < term.groups; ++g) {
      double* t = out.t.data() + q*g;
      for (std::size_t a = 0; a < q; ++a) t[a] = z[term.first + g + term.groups*a];
      for (std::size_t c = 0; c < p; ++c) {
        double* w = out.W.data() + q*(c + p*g);
        for (std::size_t a = 0; a < q; ++a) if (free[a]) {
          w[a] = spans_[b].map[a + q*(at[c] + all*g)];
          for (std::size_t j = 0; j < a; ++j) w[a] -= A[a + q*j]*w[j];
          w[a] /= A[a*(q + 1)];
          t[a] += w[a]*beta[out.columns[c]];
        }
      }
    }
    return out;
  }
  // Substitute the fixed group predictors of `Effects::center()`.
  void condition(std::size_t b, const Centered& own, const Vec& beta, Vec& P, Vec& h) const {
    const std::size_t p = h.size(), k = own.columns.size(), q = rows_.terms[b].axes, groups = rows_.terms[b].groups;
    for (std::size_t c : own.columns) for (std::size_t j = 0; j < p; ++j) {
      h[j] -= P[j + p*c]*beta[c];
      P[j + p*c] = P[c + p*j] = 0.;
    }
    for (std::size_t c : own.columns) h[c] = 0.;
    for (std::size_t g = 0; g < groups; ++g) for (std::size_t c = 0; c < k; ++c) for (std::size_t a = 0; a < q; ++a) {
      const double* W = own.W.data() + q*k*g;
      h[own.columns[c]] += W[a + q*c]*own.t[a + q*g];
      for (std::size_t j = 0; j < k; ++j) P[own.columns[c] + p*own.columns[j]] += W[a + q*c]*W[a + q*j];
    }
  }
  // Inverse translation in `Effects::center()`.
  void innovations(std::size_t b, const Centered& own, const Vec& beta, Vec& z) const {
    const reduced::RowTerm& term = rows_.terms[b];
    const std::size_t k = own.columns.size(), q = term.axes;
    for (std::size_t g = 0; g < term.groups; ++g) for (std::size_t a = 0; a < q; ++a) {
      double value = own.t[a + q*g];
      for (std::size_t c = 0; c < k; ++c) value -= own.W[a + q*(c + k*g)]*beta[own.columns[c]];
      z[term.first + g + term.groups*a] = value;
    }
  }
  std::size_t terms() const { return rows_.terms.size(); }

  // Expand repeated factors for `Effects::update()` as in `bt::reduced::reduce()`.
  std::vector<Vec> factors(const Vec& loadings) const {
    std::vector<Vec> out;
    const double* x = loadings.data();
    for (const reduced::RowTerm& t : rows_.terms) {
      Vec A(t.axes*t.axes, 0.);
      reduced::expand_loadings(x, t.axes, t.copies, A.data());
      x += t.loads();
      out.push_back(std::move(A));
    }
    return out;
  }
  // The first stacked loading of each term
  std::vector<std::size_t> offsets() const {
    std::vector<std::size_t> out(1, 0);
    for (const reduced::RowTerm& t : rows_.terms) out.push_back(out.back() + t.loads());
    return out;
  }

  // Contribution of one term to the predictor in `Effects::update()`.
  Vec part(std::size_t b, const Vec& A, const Vec& z) const {
    const reduced::RowTerm& t = rows_.terms[b];
    Vec out(rows_.n, 0.), v(t.axes);
    for (std::size_t i = 0; i < rows_.n; ++i) {
      loading(t, A, i, v);
      const std::size_t g = reduced::idx(t.group, i);
      for (std::size_t a = 0; a < t.axes; ++a) out[i] += v[a]*z[t.first + g + t.groups*a];
    }
    return out;
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' One group given all other effects
  //'
  //' Each group gets a Gaussian proposal followed by `Effects::elliptical()`.
  //'
  //' @section Model and estimand of a group innovation update:
  //' For one group let \eqn{x=b+Vz} in its rows, with all other terms in
  //' \eqn{b}. Preserve \eqn{\pi(z)\propto\varphi(z)e^{\ell(x)}} where
  //' \eqn{\varphi} is standard normal and `Conditional::sum()` gives
  //' the full score, including rows outside this group.
  //'
  //' @section Derivation:
  //' 1. `loading` forms each row \eqn{v_i^\top=Z_i A} of `V`. Use the
  //'    auxiliary `level` \eqn{c} from `Approximation::excess()`, zero
  //'    for ordinary links. With \eqn{W=\mathrm{diag}(w_i)} the proposal
  //'    log kernel is \eqn{-z^\top z/2+F(b+Vz+c)} for the working rows.
  //'    Its precision and linear term are
  //' \deqn{H=I+V^\top WV,\qquad h=V^\top[k-W(b+c)].}
  //' 2. `factor` overwrites `H` by \eqn{L} with \eqn{LL^\top=H}.
  //'    `forward` and `backward` put the draw
  //'    \eqn{L^{-\top}(L^{-1}h+\epsilon)} in `mean` for standard normal
  //'    \eqn{\epsilon}. This is the exact conditional for the working rows.
  //' 3. Given \eqn{c} the draw is independent of the old group. Averaging
  //'    over its conditional shift makes the proposal reversible for
  //'    \eqn{\varphi(z)e^{B(x)}} as in `Approximation::excess()`.
  //'    With `by` the increments from changed rows, `change` computes
  //'    \eqn{\Delta\ell-\Delta B}. For normalized scales use `rest`
  //'    \eqn{=R}, `pull` \eqn{=\Delta R} and `weight` \eqn{=T} over all rows.
  //' \deqn{\Delta B=\sum_i[k_i-w_i(x_i'+x_i)/2](x_i'-x_i)+\Delta R(2R+\Delta R)/(2T).}
  //'
  //' @section What must not change:
  //' Omit the last term only without the shift. Keep `eta`, `all` and
  //' `rest` current through both moves before visiting the next group.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-rows.R`
  //' * `tests/testthat/test-maths-row-gates.R`
  //' * `maths/checks/row-proposals.wl`
  //' @noRd
  template<class RNG>
  void update(const std::vector<Vec>& A, const Approximation& own, const Conditional& target, Vec& z, Vec& eta, RNG& rng) const {
    const Vec &k = own.k, &w = own.w;
    const bool averaged = target.averaged();
    const double weight = averaged ? own.weight() : 1.;
    for (std::size_t b = 0; b < terms(); ++b) {
      Totals all;
      double rest = 0.;
      if (averaged) {
        all = target.totals(eta);
        rest = own.pull(eta);
      }
      const reduced::RowTerm& t = rows_.terms[b];
      const std::size_t q = t.axes;
      Vec H, mean(q), next(q), V;
      for (std::size_t g = 0; g < t.groups; ++g) {
        const std::size_t first = start_[b][g], count = start_[b][g + 1] - first;
        V.assign(count*q, 0.);
        H.assign(q*q, 0.);
        std::fill(mean.begin(), mean.end(), 0.);
        for (std::size_t a = 0; a < q; ++a) H[a*(q + 1)] = 1.;
        Vec v(q);
        // The exact steps leave the law of the level given the predictor.
        const double level = averaged ? rest/weight + rng.normal()/std::sqrt(weight) : 0.;
        for (std::size_t r = 0; r < count; ++r) {
          const std::size_t i = order_[b][first + r];
          loading(t, A[b], i, v);
          double own = 0.;
          for (std::size_t a = 0; a < q; ++a) own += v[a]*z[t.first + g + t.groups*a];
          const double pull = k[i] - w[i]*(eta[i] + level - own);
          for (std::size_t a = 0; a < q; ++a) {
            V[r + count*a] = v[a];
            mean[a] += v[a]*pull;
            for (std::size_t c = 0; c <= a; ++c) H[a + q*c] += w[i]*v[a]*v[c];
          }
        }
        if (!factor(H, q)) throw std::runtime_error("The precision of a group effect is not representable.");
        forward(H, q, mean);
        for (double& x : mean) x += rng.normal();
        backward(H, q, mean);
        double change = 0., pull = 0.;
        Totals by;
        next.assign(count, 0.);
        for (std::size_t r = 0; r < count; ++r) {
          const std::size_t i = order_[b][first + r];
          next[r] = eta[i];
          for (std::size_t a = 0; a < q; ++a) next[r] += V[r + count*a]*(mean[a] - z[t.first + g + t.groups*a]);
          by.add(target.part(i, next[r]));
          by.add(target.part(i, eta[i]), -1.);
          change -= (k[i] - .5*w[i]*(next[r] + eta[i]))*(next[r] - eta[i]);
          pull -= w[i]*(next[r] - eta[i]);
        }
        change += target.change(all, by);
        if (averaged) change -= .5*pull*(2.*rest + pull)/weight;
        if (std::log(rng.uniform()) < change) {
          all.add(by);
          rest += pull;
          for (std::size_t r = 0; r < count; ++r) eta[order_[b][first + r]] = next[r];
          for (std::size_t a = 0; a < q; ++a) z[t.first + g + t.groups*a] = mean[a];
        }
        const auto weighted = [&] {
          double sum = 0.;
          for (std::size_t r = 0; r < count; ++r) sum += w[order_[b][first + r]]*eta[order_[b][first + r]];
          return sum;
        };
        const double before = averaged ? weighted() : 0.;
        elliptical(b, g, V, target, all, z, eta, rng);
        if (averaged) rest += before - weighted();
      }
    }
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Elliptical slice update of a group
  //'
  //' The slice step of Murray, Adams and MacKay (2010) uses the exact rows.
  //'
  //' @section Model and estimand of the angular update:
  //' Preserve \eqn{\varphi(z)e^{\ell(b+Vz)}} up to normalization, conditional
  //' on all other groups as in `Effects::update()`. Here \eqn{\varphi} is
  //' standard normal and \eqn{\ell} is the joint log likelihood.
  //'
  //' @section Derivation:
  //' 1. Draw an independent standard normal vector `other` \eqn{u}. Rotating
  //'    \eqn{(z,u)} preserves the joint normal density and has unit Jacobian.
  //'    The first vector becomes \eqn{z\cos\theta+u\sin\theta}.
  //' 2. Draw a uniform height below the current likelihood. Its log relative
  //'    to that likelihood is `level` \eqn{\sim-\mathrm{Exp}(1)}. Conditional
  //'    on the height the angle is uniform on the allowed part of the circle.
  //' 3. Use `base`, `own` and `turn` to test that slice.
  //' \deqn{\ell(b+Vz\cos\theta+Vu\sin\theta)-\ell(b+Vz)>\mathrm{level}.}
  //'    A random full turn brackets zero. On rejection shrink the side
  //'    containing the rejected angle. The same rejected angles would keep
  //'    both endpoints of the move in the bracket in reverse, giving equal
  //'    path probabilities. Exhausting the attempts leaves the state fixed.
  //'
  //' @section What must not change:
  //' Use `Conditional::change` with full totals for normalized scales.
  //' The Gaussian prior is already in the rotation.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-rows.R`
  //' * `tests/testthat/test-maths-row-gates.R`
  //' @noRd
  template<class RNG>
  void elliptical(std::size_t b, std::size_t g, const Vec& V, const Conditional& target, Totals& all, Vec& z, Vec& eta, RNG& rng) const {
    const reduced::RowTerm& t = rows_.terms[b];
    const std::size_t q = t.axes, first = start_[b][g], count = start_[b][g + 1] - first;
    Vec from(q), other(q), base(count), own(count, 0.), turn(count, 0.), next(count);
    const double level = -rng.exponential();
    Totals before;
    for (std::size_t a = 0; a < q; ++a) {
      from[a] = z[t.first + g + t.groups*a];
      other[a] = rng.normal();
    }
    for (std::size_t r = 0; r < count; ++r) {
      const std::size_t i = order_[b][first + r];
      for (std::size_t a = 0; a < q; ++a) {
        own[r] += V[r + count*a]*from[a];
        turn[r] += V[r + count*a]*other[a];
      }
      base[r] = eta[i] - own[r];
      before.add(target.part(i, eta[i]), -1.);
    }
    if (!std::isfinite(before.value)) return;
    double angle = 2.*3.14159265358979323846*rng.uniform(), lo = angle - 2.*3.14159265358979323846, hi = angle;
    for (int step = 0; step < 200; ++step) {
      const double c = std::cos(angle), s = std::sin(angle);
      Totals by = before;
      for (std::size_t r = 0; r < count; ++r) {
        next[r] = base[r] + c*own[r] + s*turn[r];
        by.add(target.part(order_[b][first + r], next[r]));
      }
      if (target.change(all, by) > level) {
        all.add(by);
        for (std::size_t r = 0; r < count; ++r) eta[order_[b][first + r]] = next[r];
        for (std::size_t a = 0; a < q; ++a) z[t.first + g + t.groups*a] = c*from[a] + s*other[a];
        return;
      }
      (angle < 0. ? lo : hi) = angle;
      angle = lo + (hi - lo)*rng.uniform();
    }
  }

  // Whether `keep` leaves the effects unchanged, see `Effects::log_prior()`.
  // Each axis needs an innovation of its own in both factors or in neither,
  // and no effect may follow from those of other axes.
  bool keeps(const std::vector<Vec>& from, const std::vector<Vec>& to) const {
    for (std::size_t b = 0; b < terms(); ++b) {
      const std::size_t q = rows_.terms[b].axes;
      for (std::size_t a = 0; a < q; ++a) {
        if ((from[b][a*(q + 1)] == 0.) != (to[b][a*(q + 1)] == 0.) || follows(to[b], q, a)) return false;
      }
    }
    return true;
  }
  // Apply the transformation in `Effects::log_prior()` to every term.
  void keep(const std::vector<Vec>& from, const std::vector<Vec>& to, const Vec& z, Vec& next) const {
    next = z;
    for (std::size_t b = 0; b < terms(); ++b) keep(b, from[b], to[b], z, next);
  }
  // Sum the term densities in `Effects::log_prior()`.
  double log_prior(const std::vector<Vec>& A, const Vec& z) const {
    double sum = 0.;
    for (std::size_t b = 0; b < terms(); ++b) sum += log_prior(b, A[b], z);
    return sum;
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Joint gate and innovation proposal
  //'
  //' `gate_proposals` flips one gate and proposes the affected terms together.
  //'
  //' @section Model and estimand of a row gate outside the exact Gaussian block:
  //' For gate state \eqn{s} and innovations \eqn{z} of terms whose factors
  //' change, preserve the `.rows_code()` posterior conditional on the rest.
  //' Let \eqn{p_s} include all graph prior factors except innovations and
  //' \eqn{\ell_s} be `Conditional::sum()` at the resulting predictor.
  //' \deqn{\pi(s,z)\propto p_s e^{\ell_s(z)}\prod_b\varphi(z_b).}
  //'
  //' @section Derivation:
  //' 1. For each state form `base` with all changing terms removed. Use
  //'    `Effects::approximate()` independently for each such term against
  //'    that base, giving \eqn{q_s(z)=\prod_b q_{sb}(z_b)}. With no
  //'    loadings the corresponding proposal is the innovation prior.
  //' 2. For normalized scales `maximize` first uses `base`. Alternate
  //'    five conditional mode calculations and gain updates before
  //'    constructing the proposal. Each search starts at zero so neither
  //'    direction depends on the innovations being replaced.
  //' 3. Evaluate the old innovations under their reverse proposal and
  //'    draw new ones under the forward proposal. The flip is symmetric.
  //'    Accept a move from \eqn{(s,z)} to \eqn{(t,z')} with probability
  //' \deqn{\min\left(1,\frac{p_t e^{\ell_t(z')}\prod_b\varphi(z'_b)\,q_s(z)}{p_s e^{\ell_s(z)}\prod_b\varphi(z_b)\,q_t(z')}\right).}
  //'    `propose` returns each log prior minus log proposal. Their sum
  //'    plus the graph log prior and exact log likelihood gives `value`.
  //'
  //' @section What must not change:
  //' Evaluate the exact score with all changed terms restored. This is
  //' a joint Metropolis move. Only `Conditional::gaussian_rows()` permits
  //' the integrated Gaussian gate calculation here.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-rows.R`
  //' * `tests/testthat/test-maths-row-gates.R`
  //' * `maths/checks/row-proposals.wl`
  //' @noRd
  template<class RNG>
  double propose(std::size_t b, const Vec& A, const Vec& base, const Conditional& target, bool draw, Vec& z, RNG& rng) const {
    if (target.averaged()) {
      Vec eta = base;
      target.maximize(eta);
      for (int step = 0; step < 5; ++step) {
        Vec mode = z;
        approximate(b, A, base, target, 0, mode, rng, Vec());
        eta = part(b, A, mode);
        for (std::size_t i = 0; i < rows_.n; ++i) eta[i] += base[i];
        target.maximize(eta);
      }
    }
    return approximate(b, A, base, target, draw ? 1 : 2, z, rng, target.averaged() ? level(b, A) : Vec());
  }

  // Unit direction of the innovations that shifts the predictor by a constant,
  // for `Effects::approximate()`. Empty if the term has none, if the map
  // in `ones_` uses an axis without an innovation or if an axis follows from
  // earlier ones. The last two only cost the refresh.
  Vec level(std::size_t b, const Vec& A) const {
    const reduced::RowTerm& t = rows_.terms[b];
    const std::size_t q = t.axes;
    Vec out = ones_[b];
    double sum = 0.;
    for (std::size_t g = 0; g*q < out.size(); ++g) for (std::size_t a = 0; a < q; ++a) {
      double& w = out[a + q*g];
      if (A[a*(q + 1)] == 0.) {
        if (w != 0. || follows(A, q, a)) return Vec();
        continue;
      }
      for (std::size_t j = 0; j < a; ++j) w -= A[a + q*j]*out[j + q*g];
      w /= A[a*(q + 1)];
      sum += w*w;
    }
    for (double& w : out) w /= std::sqrt(sum);
    return out;
  }
  // Restore the prior coordinate along the shift in `Effects::approximate()`.
  template<class RNG>
  void refresh(std::size_t b, const Vec& level, Vec& z, RNG& rng) const {
    if (level.empty()) return;
    const reduced::RowTerm& t = rows_.terms[b];
    double move = rng.normal();
    for (std::size_t g = 0; g < t.groups; ++g) for (std::size_t a = 0; a < t.axes; ++a) move -= level[a + t.axes*g]*z[t.first + g + t.groups*a];
    for (std::size_t g = 0; g < t.groups; ++g) for (std::size_t a = 0; a < t.axes; ++a) z[t.first + g + t.groups*a] += move*level[a + t.axes*g];
  }

private:
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Density correction for the gate proposal
  //'
  //' Tasks zero, one and two find modes, draw innovations and score them.
  //'
  //' @section Model and estimand of the innovation proposal ratio:
  //' For a term in `Effects::propose()` return \eqn{\log[\varphi(z)/q(z)]}
  //' with standard normal prior and the actual proposal density, including
  //' any independent replacement of the common level.
  //'
  //' @section Derivation:
  //' 1. Per group start `at` at zero. With `V` as in `Effects::update()`
  //'    and row slopes and negative curvatures \eqn{g,h}, use score
  //'    \eqn{V^\top g-z} and precision \eqn{H=I+V^\top\mathrm{diag}(\max(h,0))V}.
  //'    Halve the Newton step until the working log posterior does not
  //'    decrease. Stack the final centers \eqn{m} and factors \eqn{LL^\top=H}.
  //' 2. Draw \eqn{z=m+L^{-\top}e} with standard normal `e`, or recover
  //'    \eqn{e=L^\top(z-m)}. The Jacobian \eqn{|L|} gives `log_det`.
  //'    The equal normalizing powers of \eqn{2\pi} cancel in `answer`.
  //' \deqn{\log(\varphi/q_0)=(e^\top e-z^\top z)/2-\log|L|.}
  //' 3. If `level` supplies a unit direction \eqn{v} shifting all log
  //'    scales equally, `refresh` replaces `own` \eqn{u=v^\top z} by an
  //'    independent standard normal. The exact likelihood ignores it.
  //'    Integrate the original proposal along that line. Set `curvature`
  //'    \eqn{C=\|L^\top v\|^2} and `slope` \eqn{S=e^\top L^\top v}.
  //' \deqn{\int q_0(z+tv)dt=q_0(z)\sqrt{2\pi/C}\exp(S^2/(2C)).}
  //' 4. Multiply by \eqn{\varphi_1(u)} for the new coordinate. Thus add
  //'    \eqn{(u^2+\log C-S^2/C)/2} to `answer`. The result is independent
  //'    of the coordinate replaced, so it can be computed before refresh.
  //'
  //' @section What must not change:
  //' Use the same factors for drawing and scoring. Integrate one common
  //' direction across the entire term, only when `level` finds it.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-rows.R`
  //' * `tests/testthat/test-maths-row-gates.R`
  //' * `maths/checks/row-proposals.wl`
  //' @noRd
  template<class RNG>
  double approximate(std::size_t b, const Vec& A, const Vec& base, const Conditional& target, int task, Vec& z, RNG& rng, const Vec& level) const {
    const reduced::RowTerm& t = rows_.terms[b];
    const std::size_t q = t.axes;
    const bool draw = task == 1;
    double answer = 0., curvature = 0., slope = 0., own = 0.;
    Vec V, H, score, at(q), trial(q), v(q);
    for (std::size_t g = 0; g < t.groups; ++g) {
      const std::size_t first = start_[b][g], count = start_[b][g + 1] - first;
      V.assign(count*q, 0.);
      bool any = false;
      for (std::size_t r = 0; r < count; ++r) {
        loading(t, A, order_[b][first + r], v);
        for (std::size_t a = 0; a < q; ++a) {
          V[r + count*a] = v[a];
          any = any || v[a] != 0.;
        }
      }
      const auto predictor = [&](const Vec& x, std::size_t r) {
        double value = base[order_[b][first + r]];
        for (std::size_t a = 0; a < q; ++a) value += V[r + count*a]*x[a];
        return value;
      };
      const auto density = [&](const Vec& x) {
        double value = 0.;
        for (std::size_t r = 0; r < count; ++r) value += target(order_[b][first + r], predictor(x, r));
        return value;
      };
      const auto length = [](const Vec& x) {
        double sum = 0.;
        for (double value : x) sum += value*value;
        return sum;
      };
      std::fill(at.begin(), at.end(), 0.);
      H.assign(q*q, 0.);
      for (std::size_t a = 0; a < q; ++a) H[a*(q + 1)] = 1.;
      if (any) {
        double value = density(at);
        for (int step = 0; step < 30; ++step) {
          H.assign(q*q, 0.);
          score.assign(q, 0.);
          for (std::size_t a = 0; a < q; ++a) { H[a*(q + 1)] = 1.; score[a] = -at[a]; }
          for (std::size_t r = 0; r < count; ++r) {
            const auto slope = target.slopes(order_[b][first + r], predictor(at, r));
            const double weight = std::max(slope.second, 0.);
            for (std::size_t a = 0; a < q; ++a) {
              score[a] += V[r + count*a]*slope.first;
              for (std::size_t c = 0; c <= a; ++c) H[a + q*c] += weight*V[r + count*a]*V[r + count*c];
            }
          }
          if (!factor(H, q)) return -HUGE_VAL;
          forward(H, q, score);
          const double size = length(score);
          backward(H, q, score);
          if (size < 1e-8) break;
          double scale = 1.;
          for (int half = 0; half < 30; ++half, scale *= .5) {
            for (std::size_t a = 0; a < q; ++a) trial[a] = at[a] + scale*score[a];
            const double next = density(trial) - .5*length(trial);
            if (next >= value) {
              value = next;
              at = trial;
              break;
            }
          }
          if (scale < 1e-8) break;
        }
      }
      if (task == 0) {
        for (std::size_t a = 0; a < q; ++a) z[t.first + g + t.groups*a] = at[a];
        continue;
      }
      Vec e(q);
      double log_det = 0.;
      for (std::size_t a = 0; a < q; ++a) log_det += std::log(H[a*(q + 1)]);
      if (draw) {
        Vec x(q);
        for (std::size_t a = 0; a < q; ++a) x[a] = e[a] = rng.normal();
        backward(H, q, x);
        for (std::size_t a = 0; a < q; ++a) z[t.first + g + t.groups*a] = at[a] + x[a];
      } else {
        Vec x(q);
        for (std::size_t a = 0; a < q; ++a) x[a] = z[t.first + g + t.groups*a] - at[a];
        for (std::size_t a = 0; a < q; ++a) for (std::size_t c = a; c < q; ++c) e[a] += H[c + q*a]*x[c];
      }
      for (std::size_t a = 0; a < q; ++a) trial[a] = z[t.first + g + t.groups*a];
      answer += .5*length(e) - .5*length(trial) - log_det;
      if (level.empty()) continue;
      for (std::size_t a = 0; a < q; ++a) {
        double turned = 0.;
        for (std::size_t c = a; c < q; ++c) turned += H[c + q*a]*level[c + q*g];
        curvature += turned*turned;
        slope += turned*e[a];
        own += level[a + q*g]*trial[a];
      }
    }
    if (level.empty()) return answer;
    if (draw) refresh(b, level, z, rng);
    return answer + .5*(own*own + std::log(curvature) - slope*slope/curvature);
  }

public:

  // A row without an innovation of its own that depends on those of other axes
  static bool follows(const Vec& A, std::size_t q, std::size_t a) {
    if (A[a*(q + 1)] != 0.) return false;
    for (std::size_t j = 0; j < a; ++j) if (A[a + q*j] != 0.) return true;
    return false;
  }
  // Triangular back transformation in `Effects::log_prior()`.
  void keep(std::size_t b, const Vec& B, const Vec& A, const Vec& from, Vec& to) const {
    const reduced::RowTerm& t = rows_.terms[b];
    const std::size_t q = t.axes;
    for (std::size_t g = 0; g < t.groups; ++g) for (std::size_t i = 0; i < q; ++i) {
      if (A[i*(q + 1)] == 0.) continue;
      double u = 0.;
      for (std::size_t j = 0; j <= i; ++j) u += B[i + q*j]*from[t.first + g + t.groups*j];
      for (std::size_t j = 0; j < i; ++j) u -= A[i + q*j]*to[t.first + g + t.groups*j];
      to[t.first + g + t.groups*i] = u/A[i*(q + 1)];
    }
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Scale and correlation updates in two coordinate systems
  //'
  //' `loading_steps` uses both representations of the same group effects.
  //'
  //' @section Model and estimand of the conditional loading density:
  //' Under `.rows_code()` let \eqn{u_g=A z_g}, \eqn{z_g\sim N_q(0,I)}
  //' independently for \eqn{G} groups. Given coefficients and other
  //' parameters preserve \eqn{p(a)\prod_g\varphi(z_g)e^{\ell(u)}} for
  //' loading parameters \eqn{a} with factor \eqn{A=A(a)}.
  //'
  //' @section Derivation:
  //' 1. In innovation coordinates hold \eqn{z} fixed. Slice the prior
  //'    times the likelihood from `Conditional::sum()` at the new effects.
  //'    The innovation prior is constant and no determinant enters.
  //' 2. In centered coordinates hold \eqn{u} fixed. `keep` takes the old
  //'    factor \eqn{B} and solves \eqn{A z'_g=B z_g} in triangular order.
  //'    At a structurally zero row retain its innovation. For free pivots
  //'    \eqn{J} the inverse Jacobian per group is
  //'    \eqn{\prod_{j\in J}|A_{jj}|^{-1}}. The likelihood cancels.
  //'    `log_prior` returns the following up to \eqn{-Gq\log(2\pi)/2}.
  //' \deqn{-\tfrac12\sum_g\|z'_g\|^2-G\sum_{j\in J}\log|A_{jj}|.}
  //' 3. Add the parameter log prior in either slice coordinate. For a
  //'    positive primitive \eqn{r} and `own_log` \eqn{y=p\log r},
  //'    \eqn{\log|dr/dy|=y/p-\log|p|}. `random_steps` drops the constant.
  //'    A budget variance \eqn{f=e^{2y}} instead has Jacobian \eqn{2f}
  //'    already in `Radial`. Each conditional slice preserves the same
  //'    posterior after transforming back.
  //'
  //' @section What must not change:
  //' The centered derivation requires unchanged effects and a fixed set
  //' of free pivots. With a zero diagonal and a nonzero row, as for two
  //' effects with one innovation, \eqn{A z'_g=B z_g} has no solution in
  //' general. `keeps` gives such proposals density zero, so the centered
  //' slice conditions on the set \eqn{J}. From such a state the centered
  //' sweep is skipped for all terms of the predictor. The update in
  //' innovation coordinates moves between the sets.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-rows.R`
  //' * `tests/testthat/test-maths-row-gates.R`
  //' * `tests/testthat/test-r2-sampler.R`
  //' @noRd
  double log_prior(std::size_t b, const Vec& A, const Vec& z) const {
    const reduced::RowTerm& t = rows_.terms[b];
    double answer = 0.;
    for (std::size_t i = 0; i < t.axes; ++i) if (A[i*(t.axes + 1)] != 0.) answer -= static_cast<double>(t.groups)*std::log(std::abs(A[i*(t.axes + 1)]));
    for (std::size_t k = 0; k < t.axes*t.groups; ++k) answer -= .5*z[t.first + k]*z[t.first + k];
    return answer;
  }

private:
  // Solve the group span equation of `Effects::center()` even with dependent axes.
  bool combine(std::size_t b, std::size_t g, Vec x, double* m) const {
    const reduced::RowTerm& t = rows_.terms[b];
    const std::size_t q = t.axes, first = start_[b][g], count = x.size();
    // Orthogonal steps on the axes with the largest remaining lengths
    Vec Z(count*q), R(q*q, 0.), length(q, 0.), size(q, 0.), y;
    double scale = 0.;
    for (std::size_t r = 0; r < count; ++r) {
      const std::size_t i = order_[b][first + r];
      scale = std::max(scale, std::abs(x[r]));
      for (std::size_t a = 0; a < q; ++a) {
        Z[r + count*a] = t.Z[i*q + a];
        size[a] += Z[r + count*a]*Z[r + count*a];
      }
    }
    std::vector<std::size_t> pivot;
    std::vector<char> used(q, 0);
    for (std::size_t step = 0; step < std::min(q, count); ++step) {
      std::size_t best = q;
      double top = 1e-16;
      for (std::size_t a = 0; a < q; ++a) if (!used[a] && size[a] > 0.) {
        length[a] = 0.;
        for (std::size_t r = 0; r < count; ++r) length[a] += Z[r + count*a]*Z[r + count*a];
        if (length[a]/size[a] > top) { top = length[a]/size[a]; best = a; }
      }
      if (best == q) break;
      used[best] = 1;
      const double root = std::sqrt(length[best]);
      for (std::size_t r = 0; r < count; ++r) Z[r + count*best] /= root;
      R[best + q*best] = root;
      double own = 0.;
      for (std::size_t r = 0; r < count; ++r) own += Z[r + count*best]*x[r];
      for (std::size_t r = 0; r < count; ++r) x[r] -= own*Z[r + count*best];
      y.push_back(own);
      for (std::size_t a = 0; a < q; ++a) if (!used[a]) {
        double share = 0.;
        for (std::size_t r = 0; r < count; ++r) share += Z[r + count*best]*Z[r + count*a];
        for (std::size_t r = 0; r < count; ++r) Z[r + count*a] -= share*Z[r + count*best];
        R[best + q*a] = share;
      }
      pivot.push_back(best);
    }
    for (double value : x) if (std::abs(value) > 1e-10*scale) return false;
    std::fill(m, m + q, 0.);
    for (std::size_t s = pivot.size(); s-- > 0;) {
      double value = y[s];
      for (std::size_t j = s + 1; j < pivot.size(); ++j) value -= R[pivot[s] + q*pivot[j]]*m[pivot[j]];
      m[pivot[s]] = value/R[pivot[s]*(q + 1)];
    }
    return true;
  }
  // Retain columns represented in all groups for `Effects::center()`.
  Span span(std::size_t b) const {
    const reduced::RowTerm& t = rows_.terms[b];
    const std::size_t q = t.axes, p = rows_.p;
    std::vector<Vec> maps;
    Span out;
    for (std::size_t c = 0; c < p; ++c) {
      Vec map(q*t.groups, 0.);
      bool all = true, any = false;
      for (std::size_t a = 0; a < q && !any; ++a) {
        bool same = true;
        for (std::size_t i = 0; i < rows_.n && same; ++i) same = rows_.X[i*p + c] == t.Z[i*q + a];
        if (!same) continue;
        any = true;
        for (std::size_t g = 0; g < t.groups; ++g) map[a + q*g] = start_[b][g + 1] > start_[b][g];
      }
      if (!any) for (std::size_t g = 0; g < t.groups && all; ++g) {
        Vec x;
        for (std::size_t r = start_[b][g]; r < start_[b][g + 1]; ++r) x.push_back(rows_.X[order_[b][r]*p + c]);
        all = combine(b, g, x, map.data() + q*g);
      }
      if (!all || std::none_of(map.begin(), map.end(), [](double x) { return x != 0.; })) continue;
      out.columns.push_back(c);
      maps.push_back(std::move(map));
    }
    const std::size_t k = maps.size();
    out.map.resize(q*k*t.groups);
    for (std::size_t c = 0; c < k; ++c) for (std::size_t g = 0; g < t.groups; ++g) {
      std::copy(maps[c].begin() + static_cast<std::ptrdiff_t>(q*g), maps[c].begin() + static_cast<std::ptrdiff_t>(q*(g + 1)),
                out.map.begin() + static_cast<std::ptrdiff_t>(q*(c + k*g)));
    }
    return out;
  }

  // Form one row of V for `Effects::update()` and `Effects::approximate()`.
  static void loading(const reduced::RowTerm& t, const Vec& A, std::size_t i, Vec& v) {
    const double* Z = t.Z + i*t.axes;
    for (std::size_t a = 0; a < t.axes; ++a) {
      v[a] = 0.;
      for (std::size_t h = a; h < t.axes; h += t.copies) v[a] += A[h + t.axes*a]*Z[h];
    }
  }
};

} // namespace rows
} // namespace bt
#endif
