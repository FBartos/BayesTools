#ifndef BAYESTOOLS_ROW_UPDATES_H
#define BAYESTOOLS_ROW_UPDATES_H

#include "latent_rows.h"
#include "row_families.h"

// Updates of the linear predictor of one parameter of a likelihood given the
// predictors of all others. The standard normal innovations z of its group
// effects are a part of the state.
namespace bt {
namespace rows {

using Vec = std::vector<double>;

// The likelihood as a function of the predictor of parameter j. 'eta' has the
// predictors of all parameters by rows.
class Conditional {
  const Data& d_;
  std::size_t j_;
  mutable Vec eta_;

public:
  Conditional(const Data& d, std::size_t j, Vec eta) : d_(d), j_(j), eta_(std::move(eta)) {
    if (eta_.size() != d.n*d.m || j >= d.m) throw std::domain_error("Supply one predictor per parameter and row.");
  }
  std::size_t rows() const { return d_.n; }

  double operator()(std::size_t i, double x) const {
    double* own = eta_.data() + i*d_.m;
    own[j_] = x;
    const double value = log_density(d_, i, own);
    return std::isnan(value) ? -HUGE_VAL : value;
  }
  double sum(const Vec& x) const {
    double sum = 0.;
    for (std::size_t i = 0; i < d_.n; ++i) sum += (*this)(i, x[i]);
    return sum;
  }

  // First derivative and minus the second derivative by central differences.
  // They only shape proposals.
  std::pair<double, double> slopes(std::size_t i, double x) const {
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
    return j_ == 0 && d_.law != Law::kNegBinomial ? Positive(eta_[i*d_.m + 1], d_.link_of(1)).value : 1.;
  }
};

// A quadratic function k x - w x^2/2 for every row, which only proposes. It has
// the mean slope and the mean curvature over the predictors of a window of the
// adaptation. The curvature is at least the squared slope: the maximum of the
// function then exceeds its value at the mean predictor by one half at most.
// Both agree on average over the rows of a model that fits. If a few rows have
// large slopes, as outliers do, their squares are reduced to this average, so
// that they do not concentrate the proposals.
class Approximation {
  Vec x_, first_, second_;
  long count_ = 0, next_ = 1, fits_ = 0;

public:
  Vec k, w;
  // Rates of acceptance of the coefficients and of the effects of each group
  // during the adaptation. Where they are low, steps along the exact density
  // are added to the proposals.
  static constexpr double kLow = .5;
  double coefficients = 0.;
  Vec groups;
  static void track(double& rate, double accepted) { rate += .05*(accepted - rate); }

  bool ready() const { return !w.empty(); }
  void add(const Conditional& target, const Vec& eta) {
    const std::size_t n = target.rows();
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
    return sum;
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
  struct Centered { std::vector<std::size_t> columns; Vec W, t; };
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
      for (std::size_t j = 0; j < t.axes; ++j) for (std::size_t i = j; i < t.axes; ++i) A[i + t.axes*j] = *x++;
      out.push_back(std::move(A));
    }
    return out;
  }
  // The first stacked loading of each term
  std::vector<std::size_t> offsets() const {
    std::vector<std::size_t> out(1, 0);
    for (const reduced::RowTerm& t : rows_.terms) out.push_back(out.back() + t.axes*(t.axes + 1)/2);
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
  // quadratic rows k x - w x^2/2 of 'own' given all other effects
  template<class RNG>
  void update(const std::vector<Vec>& A, Approximation& own, const Conditional& target, Vec& z, Vec& eta, RNG& rng, bool adapt) const {
    const Vec &k = own.k, &w = own.w;
    std::size_t all = 0;
    for (const reduced::RowTerm& t : rows_.terms) all += t.groups;
    own.groups.resize(all, 0.);
    double* rate = own.groups.data();
    for (std::size_t b = 0; b < terms(); ++b) {
      const reduced::RowTerm& t = rows_.terms[b];
      const std::size_t q = t.axes;
      Vec H, mean(q), next(q), V;
      for (std::size_t g = 0; g < t.groups; ++g, ++rate) {
        const bool exact = adapt || *rate < Approximation::kLow;
        const std::size_t first = start_[b][g], count = start_[b][g + 1] - first;
        V.assign(count*q, 0.);
        H.assign(q*q, 0.);
        std::fill(mean.begin(), mean.end(), 0.);
        for (std::size_t a = 0; a < q; ++a) H[a*(q + 1)] = 1.;
        Vec v(q);
        for (std::size_t r = 0; r < count; ++r) {
          const std::size_t i = order_[b][first + r];
          loading(t, A[b], i, v);
          double own = 0.;
          for (std::size_t a = 0; a < q; ++a) own += v[a]*z[t.first + g + t.groups*a];
          const double pull = k[i] - w[i]*(eta[i] - own);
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
        double change = 0.;
        next.assign(count, 0.);
        for (std::size_t r = 0; r < count; ++r) {
          const std::size_t i = order_[b][first + r];
          next[r] = eta[i];
          for (std::size_t a = 0; a < q; ++a) next[r] += V[r + count*a]*(mean[a] - z[t.first + g + t.groups*a]);
          change += target(i, next[r]) - target(i, eta[i]) - (k[i] - .5*w[i]*(next[r] + eta[i]))*(next[r] - eta[i]);
        }
        if (adapt) Approximation::track(*rate, change >= 0. ? 1. : change < 0. ? std::exp(change) : 0.);
        if (std::log(rng.uniform()) < change) {
          for (std::size_t r = 0; r < count; ++r) eta[order_[b][first + r]] = next[r];
          for (std::size_t a = 0; a < q; ++a) z[t.first + g + t.groups*a] = mean[a];
        }
        if (exact) elliptical(b, g, V, target, z, eta, rng);
      }
    }
  }

  // An elliptical slice step (Murray, Adams and MacKay, 2010) of the
  // innovations of one group, whose rows have the loadings V
  template<class RNG>
  void elliptical(std::size_t b, std::size_t g, const Vec& V, const Conditional& target, Vec& z, Vec& eta, RNG& rng) const {
    const reduced::RowTerm& t = rows_.terms[b];
    const std::size_t q = t.axes, first = start_[b][g], count = start_[b][g + 1] - first;
    Vec from(q), other(q), base(count), own(count, 0.), turn(count, 0.), next(count);
    double level = -rng.exponential();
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
      level += target(i, eta[i]);
    }
    if (!(level > -HUGE_VAL)) return;
    double angle = 2.*3.14159265358979323846*rng.uniform(), lo = angle - 2.*3.14159265358979323846, hi = angle;
    for (int step = 0; step < 200; ++step) {
      const double c = std::cos(angle), s = std::sin(angle);
      double value = 0.;
      for (std::size_t r = 0; r < count; ++r) {
        next[r] = base[r] + c*own[r] + s*turn[r];
        value += target(order_[b][first + r], next[r]);
      }
      if (value > level) {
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
  template<class RNG>
  double propose(std::size_t b, const Vec& A, const Vec& base, const Conditional& target, bool draw, Vec& z, RNG& rng) const {
    const reduced::RowTerm& t = rows_.terms[b];
    const std::size_t q = t.axes;
    double answer = 0.;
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
    }
    return answer;
  }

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
      for (std::size_t h = a; h < t.axes; ++h) v[a] += A[h + t.axes*a]*Z[h];
    }
  }
};

} // namespace rows
} // namespace bt
#endif
