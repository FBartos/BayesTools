#ifndef BAYESTOOLS_BINOMIAL_REDUCED_H
#define BAYESTOOLS_BINOMIAL_REDUCED_H

#include "gaussian_reduced.h"
#include "polya_gamma.h"

// A binomial likelihood with a logit link, and group effects. Two Gaussian
// forms of a row are in use:
//   its Polya-Gamma representation, exact given a random weight, and
//   the quadratic function closest to its log likelihood over the posterior,
//   which only proposes: the ratio to the likelihood is corrected exactly.
namespace bt {
namespace reduced {

// The rows of a weighted likelihood, stored with the plan whose numbers
// they determine. Read-only view of one JAGS constant:
//   header, plan, X by rows, k, offset, trials, and for each term its axes,
//   number of groups, first innovation, rows of Z, group and first position
//   of each row, and for each earlier or equal term the block of S.
constexpr std::size_t kRows = 6;

struct RowTerm {
  std::size_t axes, groups, first;
  const double *Z, *group, *start;
  std::vector<const double*> cell;   // -(x + 1) for a transposed block
};

struct Rows {
  std::size_t n, p, K, length;
  const double *plan, *X, *k, *offset, *trials;
  std::vector<RowTerm> terms;

  static std::size_t plan_length(const double* v, std::size_t available) {
    if (available < kRows || v[0] != kWeighted) throw std::domain_error("Invalid weighted likelihood.");
    return Plan::at(v, 5);
  }

  Rows(const double* v, std::size_t available) {
    length = plan_length(v, available);
    n = Plan::at(v, 1); p = Plan::at(v, 2); K = Plan::at(v, 3);
    const double *x = v + kRows, *end = v + available;
    auto take = [&](std::size_t count) {
      if (count > static_cast<std::size_t>(end - x)) throw std::domain_error("Invalid weighted likelihood.");
      const double* y = x;
      x += count;
      return y;
    };
    plan = take(length); X = take(n*p); k = take(n); offset = take(n); trials = take(n);
    for (std::size_t b = 0; b < Plan::at(v, 4); ++b) {
      RowTerm t;
      const double* h = take(3);
      t.axes = Plan::at(h, 0); t.groups = Plan::at(h, 1); t.first = Plan::at(h, 2);
      t.Z = take(n*t.axes); t.group = take(n); t.start = take(n);
      for (std::size_t a = 0; a <= b; ++a) t.cell.push_back(take(n));
      terms.push_back(std::move(t));
    }
    if (x != end) throw std::domain_error("Invalid weighted likelihood.");
  }
};

inline std::vector<double> weighted_rows(Built& built, std::size_t n, std::size_t p, const double* X, const double* k,
                                         const double* offset, const double* trials, const std::vector<Term>& terms) {
  auto count = [](std::size_t x) { return static_cast<double>(x); };
  auto& plan = built.plan;
  plan[0] = kWeighted;
  plan[1] = 0.0;
  plan.resize(plan.size() + p*(p + 1)/2 + p, 0.0);
  std::size_t K = 0, node = 0;
  for (const Term& t : terms) K += t.axes*t.groups;
  std::vector<double> v = {kWeighted, count(n), count(p), count(K), count(terms.size()), count(plan.size())};
  v.insert(v.end(), plan.begin(), plan.end());
  for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < p; ++j) v.push_back(X[i + n*j]);
  for (const double* x : {k, offset, trials}) v.insert(v.end(), x, x + n);
  std::vector<std::size_t> first;
  std::size_t innovation = 0;
  for (std::size_t b = 0; b < terms.size(); ++b) {
    const Term& t = terms[b];
    first.push_back(node);
    v.insert(v.end(), {count(t.axes), count(t.groups), count(innovation)});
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

// The plan of exp(sum_i k_i x_i - w_i x_i^2/2) for the linear terms k.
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
          for (std::size_t l = 0; l < other.axes; ++l) for (std::size_t h = 0; h < own.axes; ++h)
            s[h + own.axes*l] += w[i]*z[h]*y[l];
        } else {
          double* s = S + static_cast<std::size_t>(-at - 1.0);
          for (std::size_t h = 0; h < own.axes; ++h) for (std::size_t l = 0; l < other.axes; ++l)
            s[l + other.axes*h] += w[i]*z[h]*y[l];
        }
      }
    }
  }
  out[10] = constant;
}

// Linear predictor of every row given the innovations z.
inline void linear_predictor(const Rows& d, const double* beta, const double* loadings, const double* z, std::vector<double>& eta) {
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
      const double a = A[i + q*j];
      if (a != 0.0) for (std::size_t g = 0; g < m; ++g) u[i + q*g] += a*z[t.first + g + m*j];
    }
    for (std::size_t i = 0; i < d.n; ++i) {
      const double* own = u.data() + q*idx(t.group, i);
      for (std::size_t h = 0; h < q; ++h) eta[i] += t.Z[i*q + h]*own[h];
    }
    A += q*q;
  }
}

// Minus the log likelihood of a row for one trial, but k x
inline double log_cosh(double x) { return .5*std::abs(x) + std::log1p(std::exp(-std::abs(x))); }

// Log likelihood of the counts at the predictor base + scale part
inline double log_likelihood(const Rows& d, const std::vector<double>& base, const std::vector<double>& part, double scale) {
  double sum = 0.;
  for (std::size_t i = 0; i < d.n; ++i) {
    const double x = base[i] + scale*part[i];
    sum += d.k[i]*x - d.trials[i]*log_cosh(x);
  }
  return sum;
}

// Independent draws of the Polya-Gamma weights of all rows.
class WeightLaw {
  std::vector<int> terms_;

public:
  WeightLaw(const double* trials, std::size_t n) {
    for (std::size_t i = 0; i < n; ++i) terms_.push_back(polya::terms(trials[i]));
  }
  template<class RNG>
  void draw(const double* trials, const double* eta, double* weight, RNG& rng) const {
    for (std::size_t i = 0; i < terms_.size(); ++i) weight[i] = polya::draw(trials[i], eta[i], terms_[i], rng);
  }
};

// The quadratic approximation k x - w x^2/2 of every row. For a normal
// posterior of x with E(x) = m, its least-squares fit has the curvature
// w = -E(l''(x)) and the slope k - w m = E(l'(x)).
class Surrogate {
  std::vector<double> x_, first_, second_;
  double complete_ = 0.;
  long count_ = 0;

public:
  std::vector<double> k, w;
  double information = 1.;   // observed information relative to that given the weights

  bool ready() const { return !w.empty(); }
  long count() const { return count_; }

  void add(const Rows& d, const std::vector<double>& eta) {
    if (!count_) { x_.assign(d.n, 0.); first_ = second_ = x_; complete_ = 0.; }
    ++count_;
    for (std::size_t i = 0; i < d.n; ++i) {
      const double x = eta[i], a = std::exp(-std::abs(x)), v = a/((1. + a)*(1. + a));
      x_[i] += x;
      first_[i] += d.k[i] - .5*d.trials[i]*std::tanh(.5*x);
      second_[i] += d.trials[i]*v;
      complete_ += d.trials[i]*(std::abs(x) < 1e-4 ? .25 : .5*std::tanh(.5*x)/x);
    }
  }
  void fit(const Rows& d) {
    k.resize(d.n);
    w.resize(d.n);
    double total = 0.;
    for (std::size_t i = 0; i < d.n; ++i) {
      w[i] = second_[i]/count_;
      k[i] = (first_[i] + w[i]*x_[i])/count_;
      total += second_[i];
    }
    information = total/complete_;
    count_ = 0;
  }
  // Log ratio of the likelihood to the approximation.
  double excess(const Rows& d, const std::vector<double>& eta) const {
    double sum = 0.;
    for (std::size_t i = 0; i < d.n; ++i) {
      const double x = eta[i];
      sum += (d.k[i] - k[i])*x + .5*w[i]*x*x - d.trials[i]*log_cosh(x);
    }
    return sum;
  }
};

} // namespace reduced
} // namespace bt
#endif
