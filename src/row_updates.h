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

// Sums over rows that determine the likelihood: the log densities, and for an
// SD with an average the sums of the variances and of the squared residuals
struct Totals {
  double value = 0., spread = 0., square = 0.;
  void add(const Totals& x, double sign = 1.) {
    value += sign*x.value;
    spread += sign*x.spread;
    square += sign*x.square;
  }
};

// The likelihood as a function of the predictor of parameter j. 'eta' has the
// predictors of all parameters by rows.
//
// The predictor x of an SD with the average s has the log likelihood
//   -sum(x) + n/2 log(S/N) - S Q/(2 N),  S = sum(size exp(2 x)),
//   Q = sum(size r^2 exp(-2 x))/s^2,  N = sum(size),
// with the residuals r. It does not change with the level of x. The rows given
// S are independent, with the log densities -x - q exp(-2 x)/2.
class Conditional {
  const Data& d_;
  std::size_t j_;
  mutable Vec eta_;
  Vec square_;                 // size r^2/s^2 of an SD with an average
  double weight_ = 0.;
  mutable double gain_ = 1.;   // S/N

public:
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
  Totals totals(const Vec& x) const {
    Totals out;
    for (std::size_t i = 0; i < d_.n; ++i) out.add(part(i, x[i]));
    return out;
  }
  // The change of the log likelihood when the totals 'at' change by 'by'
  double change(const Totals& at, const Totals& by) const {
    if (!averaged()) return by.value;
    const double value = by.value + .5*static_cast<double>(d_.n)*std::log1p(by.spread/at.spread) -
      .5*(by.spread*(at.square + by.square) + at.spread*by.square)/weight_;
    return std::isfinite(value) ? value : -HUGE_VAL;
  }
  // The variances relative to that of the average for the rows given S, at
  // the predictor x or where their likelihood has its maximum
  void center(const Vec& x) const { gain_ = totals(x).spread/weight_; }
  void maximize(const Vec& x) const { gain_ = static_cast<double>(d_.n)/std::max(totals(x).square, 1e-300); }

  double operator()(std::size_t i, double x) const {
    if (averaged()) return -x - .5*gain_*square_[i]*std::exp(-2.*x);
    double* own = eta_.data() + i*d_.m;
    own[j_] = x;
    const double value = log_density(d_, i, own);
    return std::isnan(value) ? -HUGE_VAL : value;
  }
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

  // First derivative and minus the second derivative by central differences.
  // They only shape proposals.
  std::pair<double, double> slopes(std::size_t i, double x) const {
    if (averaged()) {
      const double q = gain_*square_[i]*std::exp(-2.*x);
      return std::isfinite(q) ? std::make_pair(q - 1., 2.*q) : std::make_pair(0., 0.);
    }
    const double h = 1e-3*unit(i), at = (*this)(i, x), up = (*this)(i, x + h), down = (*this)(i, x - h);
    const std::pair<double, double> out(.5*(up - down)/h, (2.*at - up - down)/(h*h));
    return std::isfinite(out.first) && std::isfinite(out.second) ? out : std::make_pair(0., 0.);
  }

  // Whether the rows are Gaussian, exp(k x - w x^2/2), in this predictor. Those
  // of a t law have a precision that is drawn given x and not kept.
  bool gaussian() const { return j_ == 0 && (d_.law == Law::kGaussian || d_.law == Law::kStudent); }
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
  // A change of the predictor that matters: means are in units of the data.
  double unit(std::size_t i) const {
    return j_ == 0 && (d_.law == Law::kGaussian || d_.law == Law::kStudent) ? Positive(eta_[i*d_.m + 1], d_.link_of(1)).value : 1.;
  }
};

// A quadratic function k x - w x^2/2 for every row, which only proposes. It has
// the mean slope and the mean curvature over the predictors of a window of the
// adaptation. The curvature is at least the squared slope: the maximum of the
// function then exceeds its value at the mean predictor by one half at most.
// Both agree on average over the rows of a model that fits. If a few rows have
// large slopes, as outliers do, their squares are reduced to this average, so
// that they do not concentrate the proposals.
//
// A likelihood that does not change with the level of the predictor has the
// function at x + c. The level c has a flat prior and is drawn given x, which
// adds its density to the target. The function of x alone is the integral over
// c, and 'excess' compares the likelihood with it.
class Approximation {
  Vec x_, first_, second_;
  long count_ = 0, next_ = 1, fits_ = 0;

public:
  Vec k, w;

  bool ready() const { return !w.empty(); }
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
  void finish() { if (count_ >= 20) fit(); }

  // Log ratio of the likelihood to the function
  double excess(const Conditional& target, const Vec& eta) const {
    double sum = target.sum(eta);
    for (std::size_t i = 0; i < eta.size(); ++i) sum -= (k[i] - .5*w[i]*eta[i])*eta[i];
    if (target.averaged()) {
      const double rest = pull(eta);
      sum -= .5*rest*rest/weight();
    }
    return sum;
  }
  double weight() const { return std::accumulate(w.begin(), w.end(), 0.); }
  double pull(const Vec& eta) const {
    double sum = 0.;
    for (std::size_t i = 0; i < eta.size(); ++i) sum += k[i] - w[i]*eta[i];
    return sum;
  }
  // The linear terms of the function at a new level
  template<class RNG>
  Vec linear(const Conditional& target, const Vec& eta, RNG& rng) const {
    if (!target.averaged()) return k;
    const double all = weight(), level = pull(eta)/all + rng.normal()/std::sqrt(all);
    Vec out = k;
    for (std::size_t i = 0; i < out.size(); ++i) out[i] -= w[i]*level;
    return out;
  }

private:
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

// Cholesky factor of a small matrix by columns, in place. False if it is not
// positive definite.
inline bool factor(Vec& H, std::size_t q) {
  for (std::size_t j = 0; j < q; ++j) {
    for (std::size_t k = 0; k < j; ++k) for (std::size_t i = j; i < q; ++i) H[i + q*j] -= H[i + q*k]*H[j + q*k];
    if (!(H[j + q*j] > 0.)) return false;
    const double root = std::sqrt(H[j + q*j]);
    for (std::size_t i = j; i < q; ++i) H[i + q*j] /= root;
  }
  return true;
}
inline void forward(const Vec& L, std::size_t q, Vec& x) {
  for (std::size_t i = 0; i < q; ++i) {
    for (std::size_t k = 0; k < i; ++k) x[i] -= L[i + q*k]*x[k];
    x[i] /= L[i + q*i];
  }
}
inline void backward(const Vec& L, std::size_t q, Vec& x) {
  for (std::size_t i = q; i-- > 0;) {
    for (std::size_t k = i + 1; k < q; ++k) x[i] -= L[k + q*i]*x[k];
    x[i] /= L[i + q*i];
  }
}

// The group effects of one parameter. Every term has a covariance factor A by
// columns, and row i has the effect v'z of its group with v = A'Z_i.
class Effects {
  // Columns of the design that are linear combinations of the design of a
  // random term within each of its groups, and their coefficients: axes by
  // columns by groups
  struct Span { std::vector<std::size_t> columns; Vec map; };

  const reduced::Rows& rows_;
  std::vector<std::vector<std::size_t>> start_, order_;   // rows of each group, by term
  std::vector<Span> spans_;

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
      spans_.push_back(span(start_.size() - 1));
    }
  }

  bool spans(std::size_t b) const { return !spans_[b].columns.empty(); }

  // The coefficients beta of the spanned columns and the effects u = A z of
  // term b enter the predictor by s = u + M beta only. Given s, the prior of
  // z = t - W beta is a Gaussian likelihood of beta. An axis without a scale
  // keeps its innovation.
  struct Centered {
    std::vector<std::size_t> columns;
    Vec W, t;
    // The precision of the coefficient of the first of these columns
    double slope() const {
      double sum = 0.;
      for (std::size_t g = 0; g < W.size(); g += axes*columns.size()) for (std::size_t a = 0; a < axes; ++a) sum += W[g + a]*W[g + a];
      return sum;
    }
    std::size_t axes = 0;
  };
  Centered center(std::size_t b, const Vec& A, const Vec& beta, const Vec& z) const {
    const reduced::RowTerm& term = rows_.terms[b];
    const std::size_t q = term.axes, all = spans_[b].columns.size();
    std::vector<char> free(q, 1);       // axes whose effects can absorb a change
    std::vector<char> tied(q, 0);       // or follow from those of other axes
    for (std::size_t a = 0; a < q; ++a) {
      free[a] = A[a*(q + 1)] != 0.;
      for (std::size_t j = 0; j < a; ++j) tied[a] = tied[a] || (!free[a] && A[a + q*j] != 0.);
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
  // This likelihood, exp(b'h - b'P b/2), replaces that of the rows, which is a
  // function of the other coefficients alone.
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
  // The innovations at new coefficients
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

  // Factors of all terms from the stacked lower triangles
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

  // The effect of term b on every row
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

  // Independence proposals of z for one group after the other from the
  // quadratic rows k x - w x^2/2 of 'own' given all other effects, and a step
  // along the exact density, whose tails the proposals can miss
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

  // An elliptical slice step (Murray, Adams and MacKay, 2010) of the
  // innovations of one group, whose rows have the loadings V. 'all' has the
  // totals of the likelihood.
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

  // Innovations that keep all effects when the loadings change
  void keep(const std::vector<Vec>& from, const std::vector<Vec>& to, const Vec& z, Vec& next) const {
    next = z;
    for (std::size_t b = 0; b < terms(); ++b) keep(b, from[b], to[b], z, next);
  }
  double log_prior(const std::vector<Vec>& A, const Vec& z) const {
    double sum = 0.;
    for (std::size_t b = 0; b < terms(); ++b) sum += log_prior(b, A[b], z);
    return sum;
  }

  // Draws the innovations of term b from a normal approximation of their
  // conditional density at its mode, or keeps them. 'base' has the predictor
  // without this term. Returns the log ratio of the prior density of z to the
  // density of this proposal.
  //
  // The likelihood of an SD with an average does not change along 'level', the
  // direction of z that moves the predictor of all rows alike. The coordinate
  // of z along it follows its prior. The proposal of the others is the normal
  // approximation for the rows given the sum of their variances, which has
  // its maximum for the modes, with this direction integrated out.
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

  // The direction of the innovations of term b, by axis and group and of
  // length one, that adds a constant to all rows. Empty without one, or when
  // the first column of the design is not an intercept.
  Vec level(std::size_t b, const Vec& A) const {
    for (std::size_t i = 0; i < rows_.n; ++i) if (!rows_.p || rows_.X[i*rows_.p] != 1.) return Vec();
    const reduced::RowTerm& t = rows_.terms[b];
    if (!spans(b)) return Vec();
    const Centered own = center(b, A, Vec(rows_.p, 0.), Vec(t.first + t.axes*t.groups, 0.));
    const auto found = std::find(own.columns.begin(), own.columns.end(), std::size_t(0));
    if (found == own.columns.end()) return Vec();
    const std::size_t c = static_cast<std::size_t>(found - own.columns.begin()), k = own.columns.size();
    Vec out(t.axes*t.groups);
    double sum = 0.;
    for (std::size_t g = 0; g < t.groups; ++g) for (std::size_t a = 0; a < t.axes; ++a) {
      const double w = own.W[a + t.axes*(c + k*g)];
      out[a + t.axes*g] = w;
      sum += w*w;
    }
    for (double& w : out) w /= std::sqrt(sum);
    return out;
  }
  // Draws the coordinate of the innovations of term b along 'level' from its
  // prior.
  template<class RNG>
  void refresh(std::size_t b, const Vec& level, Vec& z, RNG& rng) const {
    if (level.empty()) return;
    const reduced::RowTerm& t = rows_.terms[b];
    double move = rng.normal();
    for (std::size_t g = 0; g < t.groups; ++g) for (std::size_t a = 0; a < t.axes; ++a) move -= level[a + t.axes*g]*z[t.first + g + t.groups*a];
    for (std::size_t g = 0; g < t.groups; ++g) for (std::size_t a = 0; a < t.axes; ++a) z[t.first + g + t.groups*a] += move*level[a + t.axes*g];
  }

private:
  // The modes of term b (task 0), a draw (1), or the density at z (2)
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

  // Innovations that keep the effects u = B z of term b under the factor A.
  // An axis without an own scale keeps its innovation.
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
  // Log density of the effects of term b, up to a constant
  double log_prior(std::size_t b, const Vec& A, const Vec& z) const {
    const reduced::RowTerm& t = rows_.terms[b];
    double answer = 0.;
    for (std::size_t i = 0; i < t.axes; ++i) if (A[i*(t.axes + 1)] != 0.) answer -= static_cast<double>(t.groups)*std::log(std::abs(A[i*(t.axes + 1)]));
    for (std::size_t k = 0; k < t.axes*t.groups; ++k) answer -= .5*z[t.first + k]*z[t.first + k];
    return answer;
  }

private:
  // A column of the design in terms of the axes of term b, for one group. The
  // rank of the axes can be deficient. False if it is not a combination.
  bool combine(std::size_t b, std::size_t g, std::size_t column, double* m) const {
    const reduced::RowTerm& t = rows_.terms[b];
    const std::size_t q = t.axes, first = start_[b][g], count = start_[b][g + 1] - first;
    // Orthogonal steps on the axes with the largest remaining lengths
    Vec Z(count*q), x(count), R(q*q, 0.), length(q, 0.), size(q, 0.), y;
    double scale = 0.;
    for (std::size_t r = 0; r < count; ++r) {
      const std::size_t i = order_[b][first + r];
      x[r] = rows_.X[i*rows_.p + column];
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
      if (!any) for (std::size_t g = 0; g < t.groups && all; ++g) all = combine(b, g, c, map.data() + q*g);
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
