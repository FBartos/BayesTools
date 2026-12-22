// Joint updates of an R-squared variance budget, its coefficients and the
// residual SD in the reduced Gaussian likelihood. The updates act on the
// standardized coefficients beta/sd, whose squared lengths are the fixed
// variances, so the amounts, shares and directions of the graph follow
// from the state after each sweep. Coordinates that carry no information
// (the total of the Gamma amounts and the lengths of the normal vectors)
// are independent draws from their priors.
//
// A binomial likelihood has this form given its Polya-Gamma weights, which
// this sampler then also draws. For rare events and other extreme
// probabilities the weights carry much more information than the data, and
// the chain moves slowly. A second kind of update therefore runs the same
// sweep on a fixed quadratic approximation of the likelihood and accepts
// the result, group effects included, by the ratio of the likelihood to the
// approximation. A sweep runs forwards or backwards with equal probability,
// which makes this proposal reversible. Adaptation fits the approximation.
#include <graph/StochasticNode.h>
#include <rng/RNG.h>
#include <sampler/GraphView.h>
#include <sampler/Sampler.h>

#include "bt_sampler_runtime.h"
#include "binomial_reduced.h"

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace bt {

namespace {

using Vec = std::vector<double>;

struct BudgetSampler final : jags::Sampler {
  jags::GraphView* view;
  ResolvedGroup group;
  const BudgetPlanData& budget;
  bool adapt = true;
  std::vector<RecordPtr> reports;
  std::vector<Vec> widths;    // per chain and unit, log scale of the random half
  std::vector<int> steps;

  struct Logit {
    reduced::Surrogate surrogate;
    long next = 50, tried = 0;
    double accepted = 0., probability = 0.;
  };
  Vec row_values;
  std::unique_ptr<reduced::WeightLaw> weight_law;
  std::vector<Logit> logit;   // per chain

  // The likelihood exp(-(b'P b - 2 b'h + C) / (2 sd^2)) / sd^n / |M|^(1/2)
  struct Likelihood {
    budget::Quadratic scaled;   // of b / sd
    Vec h;
    double C = 0., log_det = 0.;
  };

  // The state of the updates.
  struct Position {
    budget::State s;
    Likelihood lik;
    Vec loading, table_state;
    double sd = 1.;
  };

  BudgetSampler(jags::GraphView* graph, ResolvedGroup g, const std::shared_ptr<std::vector<RecordPtr>>& collector)
      : Sampler(graph), view(graph), group(std::move(g)), budget(*group.budget) {
    Vec plan_values;
    budget.plan.read(0, plan_values);
    const reduced::Plan plan(plan_values.data(), plan_values.size());
    if (plan.p != budget.beta.len || budget.state.len != plan.output() || budget.scale.len != 1 ||
        budget.loading.len != std::max<std::size_t>(plan.loads, 1)) {
      throw std::runtime_error("The variance budget does not match its Gaussian likelihood");
    }
    for (const BudgetCoefficient& direct : budget.direct) if (direct.column >= plan.p) throw std::runtime_error("Invalid budget column");
    for (std::size_t j = 0; j < budget.units.size(); ++j) {
      for (std::size_t c : budget.prior.units[j].columns) if (c >= plan.p) throw std::runtime_error("Invalid budget column");
      for (std::size_t c : budget.units[j].loadings) if (c >= plan.loads) throw std::runtime_error("Invalid budget loading");
    }
    if (budget.weight >= 0) {
      budget.rows.read(0, row_values);
      const reduced::Rows rows(row_values.data(), row_values.size());
      if (rows.p != plan.p || rows.K != plan.K || rows.n != group.entries[budget.weight].node->length() ||
          static_cast<std::size_t>(budget.weight) + 1 != group.entries.size()) {
        throw std::runtime_error("The variance budget does not match its binomial likelihood");
      }
      weight_law = std::make_unique<reduced::WeightLaw>(rows.trials, rows.n);
      logit.resize(jags::nchain(view));
    }
    for (unsigned int c = 0; c < jags::nchain(view); ++c) {
      reports.push_back(std::make_shared<Record>(group.entries.front().id(), group.method, static_cast<int>(c),
                                                 static_cast<int>(group.entries.size())));
      if (collector) collector->push_back(reports.back());
      widths.emplace_back(budget.units.size(), 1.);
      steps.push_back(0);
    }
  }

  std::string name() const override { return qualified_method_name(group.ns_prefix, group.method); }
  bool isAdaptive() const override { return true; }
  void adaptOff() override {
    adapt = false;
    for (Logit& own : logit) {
      const double rate = own.tried < 10 ? 0. : own.accepted/own.tried;
      own.probability = rate/(rate + own.surrogate.information);
    }
  }
  bool checkAdaptation() const override { return true; }

  // Parts of the budget from the primitive coordinates. False when a part
  // is not a positive double.
  bool decode(const Vec& x, budget::State& s) const {
    const std::size_t k = budget.units.size();
    Vec part(k, 1.);
    if (k > 1 && budget.sticks) {
      double rest = 1.;
      for (std::size_t j = 0; j + 1 < k; ++j) {
        part[j] = rest*x[1 + j];
        rest *= 1. - x[1 + j];
      }
      part[k-1] = rest;
    } else if (k > 1) {
      double total = 0.;
      for (std::size_t j = 0; j < k; ++j) total += x[1 + j];
      for (std::size_t j = 0; j < k; ++j) part[j] = x[1 + j]/total;
    }
    const double W = x[0]/(1. - x[0]);
    s.f.assign(k, 0.);
    s.h.assign(k, 0.);
    for (std::size_t j = 0; j < k; ++j) {
      const budget::Unit& unit = budget.prior.units[j];
      const double v = W*part[j], share = unit.split() ? x[budget.units[j].share] : (unit.fixed ? 1. : 0.);
      s.f[j] = v*share;
      s.h[j] = v*(1. - share);
      if ((unit.fixed && !(s.f[j] > 0.)) || (unit.random && !(s.h[j] > 0.)) || !std::isfinite(v)) return false;
    }
    return true;
  }

  void encode(const budget::State& s, Vec& x, jags::RNG& rng) const {
    const std::size_t k = budget.units.size();
    double W = 0.;
    for (std::size_t j = 0; j < k; ++j) W += s.f[j] + s.h[j];
    x[0] = W/(1. + W);
    if (k > 1 && budget.sticks) {
      double rest = 0.;
      for (std::size_t j = k; j-- > 0;) {
        const double v = s.f[j] + s.h[j];
        rest += v;
        if (j + 1 < k) x[1 + j] = v/rest;
      }
    } else if (k > 1) {
      const double total = std::exp(budget::log_gamma_draw(budget.prior.total_shape, rng));
      for (std::size_t j = 0; j < k; ++j) x[1 + j] = total*(s.f[j] + s.h[j])/W;
    }
    for (std::size_t j = 0; j < k; ++j) {
      const BudgetUnitRefs& refs = budget.units[j];
      if (refs.share >= 0) x[refs.share] = s.f[j]/(s.f[j] + s.h[j]);
      if (refs.gate >= 0) x[refs.gate] = s.open[j];
      const std::size_t q = refs.coordinates.size();
      if (!q) continue;
      double norm = 0., length = 0.;
      for (std::size_t c = 0; c < q; ++c) {
        const double z = x[refs.coordinates[c]] = rng.normal();
        norm += z*z;
        length += s.delta[j][c]*s.delta[j][c];
      }
      if (s.open[j]) for (std::size_t c = 0; c < q; ++c) x[refs.coordinates[c]] = std::sqrt(norm/length)*s.delta[j][c];
    }
  }

  // Compare the state with the graph. A part far below the others loses
  // digits in the shares that represent it, in proportion to its size.
  bool consistent(const budget::State& s, const Vec& e, double sd, const Vec& beta, const Vec& loading, const Vec& graph) const {
    double W = 0.;
    for (std::size_t j = 0; j < budget.units.size(); ++j) W += s.f[j] + s.h[j];
    Vec fixed(e.size(), 1e-6), random(loading.size(), 1e-6);
    for (std::size_t j = 0; j < budget.units.size(); ++j) {
      const double v = s.f[j] + s.h[j], lost = 1e-6 + 1e-14*(1. + W + W/v);
      for (std::size_t c : budget.prior.units[j].columns) fixed[c] = lost;
      for (std::size_t c : budget.units[j].loadings) random[c] = lost + 1e-14*v/s.h[j];
    }
    double largest = 0.;
    for (double x : e) largest = std::max(largest, std::abs(x)*sd);
    for (std::size_t c = 0; c < e.size(); ++c) {
      if (!(std::abs(e[c]*sd - beta[c]) <= fixed[c]*std::abs(beta[c]) + 1e-12*largest)) return false;
    }
    for (std::size_t c = 0; c < loading.size(); ++c) {
      if (!(std::abs(loading[c] - graph[c]) <= random[c]*std::abs(graph[c]))) return false;
    }
    return true;
  }

  static void bind(const reduced::Plan& d, const Vec& state, Likelihood& lik) {
    const std::size_t r = d.r, p = d.p;
    const double *linear = state.data() + r*(r + 1)/2;
    // V = Q R and u = Q qy - l for the packed symmetric Q
    Vec Q(r*r), V(r*p, 0.), u(r);
    for (std::size_t i = 0, k = 0; i < r; ++i) for (std::size_t j = 0; j <= i; ++j, ++k) Q[i + r*j] = Q[j + r*i] = state[k];
    lik.C = linear[r];
    lik.log_det = linear[r + 1];
    for (std::size_t i = 0; i < r; ++i) {
      double sum = 0.;
      for (std::size_t j = 0; j < r; ++j) sum += Q[j + r*i]*d.qy[j];
      u[i] = sum - linear[i];
      lik.C += d.qy[i]*(sum - 2.*linear[i]);
    }
    for (std::size_t c = 0; c < p; ++c) for (std::size_t j = 0; j < r; ++j) {
      const double a = d.R[j + r*c];
      if (a != 0.) for (std::size_t i = 0; i < r; ++i) V[i + r*c] += Q[i + r*j]*a;
    }
    lik.scaled.p = p;
    lik.scaled.P.assign(p*p, 0.);
    lik.h.assign(p, 0.);
    for (std::size_t c = 0; c < p; ++c) {
      for (std::size_t i = 0; i < r; ++i) lik.h[c] += d.R[i + r*c]*u[i];
      for (std::size_t e = 0; e <= c; ++e) {
        double sum = 0.;
        for (std::size_t i = 0; i < r; ++i) sum += d.R[i + r*e]*V[i + r*c];
        lik.scaled.P[c + p*e] = lik.scaled.P[e + p*c] = sum;
      }
    }
  }

  static void rescale(Likelihood& lik, double sd) {
    lik.scaled.g = lik.h;
    for (double& g : lik.scaled.g) g /= sd;
  }

  double log_odds(std::size_t j, const Vec& table_state) const {
    const BudgetUnitRefs& refs = budget.units[j];
    if (refs.gate < 0 || budget.table.empty()) return refs.log_odds;
    std::size_t index = 0, bit = 0;
    for (std::size_t t = 0; t < table_state.size(); ++t) {
      if (static_cast<int>(t) == refs.table_bit) bit = std::size_t{1} << t;
      else if (table_state[t] != 0.) index += std::size_t{1} << t;
    }
    const double on = budget.table[index + bit], off = budget.table[index];
    if (!(on > 0.)) return -budget::kInf;
    return off > 0. ? std::log(on) - std::log(off) : budget::kInf;
  }

  void update(unsigned int chain, jags::RNG* rng) override {
    Vec plan_values;
    budget.plan.read(chain, plan_values);
    reduced::Plan plan(plan_values.data(), plan_values.size());
    const std::size_t k = budget.units.size(), p = plan.p;
    Vec x(view->length()), beta, state, loading;
    view->getValue(x, chain);
    budget.beta.read(chain, beta);
    budget.state.read(chain, state);
    budget.loading.read(chain, loading);
    double sd = budget.scale.read_scalar(chain);
    if (!(sd > 0. && std::isfinite(sd))) throw std::runtime_error("Invalid residual SD");

    Position now;
    budget::State& s = now.s;
    if (!decode(x, s)) throw std::runtime_error("A variance component of the budget is not representable");
    s.open.assign(k, 0);
    s.random_open.assign(k, 0);
    s.delta.assign(k, Vec());
    Likelihood& lik = now.lik;
    now.sd = sd;
    bind(plan, state, lik);
    rescale(lik, sd);
    lik.scaled.e.assign(p, 0.);
    std::vector<char> owned(p, 0);
    for (std::size_t j = 0; j < k; ++j) {
      const budget::Unit& unit = budget.prior.units[j];
      const BudgetUnitRefs& refs = budget.units[j];
      s.random_open[j] = refs.random_always;
      for (const NodeRef& gate : refs.random_gates) if (gate.read_scalar(chain) != 0.) s.random_open[j] = 1;
      const std::size_t q = refs.coordinates.size(), m = unit.columns.size();
      s.open[j] = q > 0 && (refs.gate < 0 || x[refs.gate] != 0.);
      s.delta[j].assign(q, 0.);
      double norm = 0.;
      for (int z : refs.coordinates) norm += x[z]*x[z];
      if (s.open[j] && !(norm > 0.)) throw std::runtime_error("Undefined direction of a budget term");
      if (s.open[j]) for (std::size_t c = 0; c < q; ++c) s.delta[j][c] = x[refs.coordinates[c]]*std::sqrt(s.f[j]/norm);
      for (std::size_t i = 0; i < m; ++i) {
        owned[unit.columns[i]] = 1;
        double value = 0.;
        for (std::size_t c = 0; c < q; ++c) value += unit.map[i + m*c]*s.delta[j][c];
        lik.scaled.e[unit.columns[i]] = value;
      }
    }
    // The declaration must reproduce the coefficients of the graph.
    for (std::size_t c = 0; c < p; ++c) if (!owned[c]) lik.scaled.e[c] = beta[c]/sd;
    if (!consistent(s, lik.scaled.e, sd, beta, loading, loading))
      throw std::runtime_error("The variance budget does not match its coefficients");
    now.loading = loading;
    for (const NodeRef& gate : budget.table_gates) now.table_state.push_back(gate.read_scalar(chain));

    budget::Counts counts;
    Record& report = *reports[chain];
    Vec weight;
    for (int i = 0; i < budget.sweeps; ++i) {
      if (budget.weight < 0) sweep(chain, *rng, plan, now, owned, i, false, counts);
      else logit_update(chain, *rng, plan, plan_values, now, owned, i, weight, counts);
    }

    sd = now.sd;
    Vec proposal = x;
    encode(s, proposal, *rng);
    if (budget.weight >= 0) std::copy(weight.begin(), weight.end(), proposal.begin() + budget.weight);
    for (const BudgetCoefficient& direct : budget.direct) proposal[direct.position] = lik.scaled.e[direct.column]*sd;
    if (budget.sd >= 0) proposal[budget.sd] = coordinate(std::log(sd));
    budget::State check;
    // A state outside the range of doubles is not a state of the graph.
    if (!(proposal[0] < 1.) || !decode(proposal, check)) {
      view->setValue(x, chain);
      return;
    }
    view->setValue(proposal, chain);
    if (adapt) ++steps[chain];
    if (adapt) { report.warm += static_cast<int>(counts.proposed); report.warmAccepted += static_cast<int>(counts.accepted); }
    else { report.proposed += static_cast<int>(counts.proposed); report.accepted += static_cast<int>(counts.accepted); }
    // Every other coefficient and loading is a constant of these updates.
    Vec moved;
    budget.beta.read(chain, beta);
    budget.loading.read(chain, moved);
    if (!consistent(s, lik.scaled.e, sd, beta, now.loading, moved))
      throw std::runtime_error("The variance budget does not own its coefficients and random effects");
  }

  // All updates of the budget in the likelihood that 'plan' reduces.
  // 'backward' runs the time reversal of the same steps.
  void sweep(unsigned int chain, jags::RNG& rng, const reduced::Plan& plan, Position& now, const std::vector<char>& owned,
             int index, bool backward, budget::Counts& counts) {
    const std::size_t k = budget.units.size();
    budget::State& s = now.s;
    budget::Workspace work;
    const auto unit_steps = [&](std::size_t j) {
      const budget::Unit& unit = budget.prior.units[j];
      const BudgetUnitRefs& refs = budget.units[j];
      const auto fixed = [&] {
        if (!refs.coordinates.empty()) {
          budget::update_fixed(budget.prior, s, j, log_odds(j, now.table_state), now.lik.scaled, rng, work, counts, backward);
          if (refs.table_bit >= 0) now.table_state[refs.table_bit] = s.open[j];
        } else if (unit.fixed) {
          budget::refresh_half(budget.prior, s, j, true, rng, work);
        }
      };
      if (!backward) fixed();
      if (unit.random && !s.random_open[j]) budget::refresh_half(budget.prior, s, j, false, rng, work);
      if (backward) fixed();
    };
    const auto direct_steps = [&] {
      const std::size_t count = budget.direct.size();
      for (std::size_t i = 0; i < count; ++i) coefficient(chain, rng, budget.direct[backward ? count - 1 - i : i], now.lik, now.sd);
    };
    const bool random = index == 0 || k > 1;
    if (backward) {
      if (random) random_parts(chain, rng, plan, s, now.lik, now.loading, now.sd, true);
      direct_steps();
      budget::refresh_closed(budget.prior, s, rng, work);
      for (std::size_t j = k; j-- > 0;) unit_steps(j);
      return;
    }
    for (std::size_t j = 0; j < k; ++j) unit_steps(j);
    budget::refresh_closed(budget.prior, s, rng, work);
    direct_steps();
    if (budget.sd >= 0) scale(chain, rng, s, now.lik, owned, static_cast<double>(plan.n), now.sd);
    if (random) random_parts(chain, rng, plan, s, now.lik, now.loading, now.sd, false);
  }

  void logit_update(unsigned int chain, jags::RNG& rng, reduced::Plan& plan, Vec& plan_values, Position& now,
                    const std::vector<char>& owned, int index, Vec& weight, budget::Counts& counts) {
    const reduced::Rows rows(row_values.data(), row_values.size());
    Logit& own = logit[chain];
    Vec effects(rows.K), eta, state(plan.output());
    const auto predictor = [&](const reduced::Plan& at, const Position& x, Vec& out) {
      if (rows.K) reduced::draw_effects(at, x.lik.scaled.e.data(), 1., x.loading.data(), [&rng] { return rng.normal(); }, effects.data());
      reduced::linear_predictor(rows, x.lik.scaled.e.data(), x.loading.data(), effects.data(), out);
    };
    if (index > 0) {
      reduced::weigh(rows, rows.k, weight.data(), plan_values.data());
      reduced::reduce(plan, now.loading.data(), state.data());
      bind(plan, state, now.lik);
      rescale(now.lik, 1.);
    }
    const double probability = !own.surrogate.ready() ? 0. : adapt ? .5 : own.probability;
    if (probability > 0. && rng.uniform() < probability) {
      predictor(plan, now, eta);
      Vec values(rows.length), next;
      reduced::weigh(rows, own.surrogate.k.data(), own.surrogate.w.data(), values.data());
      const reduced::Plan approximation(values.data(), values.size());
      Position moved = now;
      reduced::reduce(approximation, moved.loading.data(), state.data());
      bind(approximation, state, moved.lik);
      rescale(moved.lik, 1.);
      sweep(chain, rng, approximation, moved, owned, index, rng.uniform() < .5, counts);
      predictor(approximation, moved, next);
      const double change = own.surrogate.excess(rows, next) - own.surrogate.excess(rows, eta);
      ++own.tried;
      own.accepted += std::min(1., std::exp(change));
      if (std::log(rng.uniform()) < change) {
        now = std::move(moved);
        eta.swap(next);
      }
    } else {
      sweep(chain, rng, plan, now, owned, index, false, counts);
      predictor(plan, now, eta);
    }
    weight.resize(rows.n);
    weight_law->draw(rows.trials, eta.data(), weight.data(), rng);
    if (!adapt) return;
    own.surrogate.add(rows, eta);
    if (own.surrogate.count() < own.next) return;
    // Each window fits the approximation of the next, twice as long one.
    // The kinds of updates share the iterations in proportion to their
    // expected rates: acceptance and relative information.
    own.surrogate.fit(rows);
    own.next *= 2;
    own.tried = 0;
    own.accepted = 0.;
  }

  // A coefficient outside the budget with a prior of its own.
  void coefficient(unsigned int chain, jags::RNG& rng, const BudgetCoefficient& direct, Likelihood& lik, double sd) {
    const std::size_t p = lik.h.size(), c = direct.column;
    jags::StochasticNode* node = group.entries[direct.position].node;
    double lower, upper, pull = lik.scaled.g[c];
    node->support(&lower, &upper, 1, chain);
    for (std::size_t j = 0; j < p; ++j) if (j != c) pull -= lik.scaled.P[c + p*j]*lik.scaled.e[j];
    const double curvature = lik.scaled.P[c + p*c]/(sd*sd), mean = pull/lik.scaled.P[c + p*c]*sd;
    if (!(curvature > 0. && std::isfinite(mean))) throw std::runtime_error("Unresolved precision of a coefficient");
    const double value = budget::independent([&](double at) {
      if (!(at > lower && at < upper)) return -budget::kInf;
      node->setValue(&at, 1, chain);
      return node->logDensity(chain, jags::PDF_PRIOR) - .5*curvature*(at - mean)*(at - mean);
    }, lik.scaled.e[c]*sd, mean, curvature, rng);
    node->setValue(&value, 1, chain);
    lik.scaled.e[c] = value/sd;
  }

  double coordinate(double log_sd) const { return std::exp(log_sd/budget.sd_power); }

  // The residual SD, once with the standardized and once with the physical
  // coefficients of the budget held fixed.
  void scale(unsigned int chain, jags::RNG& rng, budget::State& s, Likelihood& lik, const std::vector<char>& owned, double n,
             double& sd) {
    const std::size_t p = owned.size(), k = budget.units.size();
    jags::StochasticNode* node = group.entries[budget.sd].node;
    double lower, upper;
    node->support(&lower, &upper, 1, chain);
    // Density of the log SD
    const auto log_prior = [&](double at) {
      const double value = coordinate(at);
      if (!(value > lower && value < upper && value > 0. && std::isfinite(value))) return -budget::kInf;
      node->setValue(&value, 1, chain);
      return node->logDensity(chain, jags::PDF_PRIOR) + at/budget.sd_power;
    };
    const auto forms = [&](double& same, double& cross, double& other) {
      same = cross = other = 0.;   // e_B'P e_B, 2 e_B'(P b - h), b'P b - 2 b'h
      for (std::size_t i = 0; i < p; ++i) {
        const double a = lik.scaled.e[i]*(owned[i] ? 1. : sd);
        (owned[i] ? cross : other) -= 2.*a*lik.h[i];
        for (std::size_t j = 0; j < p; ++j) {
          const double v = a*lik.scaled.P[i + p*j]*lik.scaled.e[j]*(owned[j] ? 1. : sd);
          (owned[i] && owned[j] ? same : owned[i] || owned[j] ? cross : other) += v;
        }
      }
    };
    double same, cross, other;
    forms(same, cross, other);
    other += lik.C;
    // Few observations leave a skewed density, for which a slice is safer.
    const double width = 4./std::sqrt(2.*n), m = n;
    const bool regular = n > 5. && other > 0.;
    const auto standardized = [&](double at) {
      const double value = std::exp(at);
      return log_prior(at) - n*at - .5*(cross/value + other/(value*value));
    };
    double t = std::log(sd);
    if (regular) {
      const double u = (std::sqrt(cross*cross + 16.*other*m) - cross)/(4.*other);
      t = budget::independent(standardized, t, -std::log(u), m + other*u*u, rng);
    } else {
      t = budget::slice(standardized, t, width, rng);
    }
    double next = std::exp(t);
    for (std::size_t i = 0; i < p; ++i) if (!owned[i]) lik.scaled.e[i] *= sd/next;
    sd = next;
    const double fit = same*sd*sd + cross*sd + other;
    budget::State moved = s;
    const auto physical = [&](double at) {
      const double value = std::exp(at), ratio = sd/value;
      for (std::size_t j = 0; j < k; ++j) if (s.open[j]) moved.f[j] = s.f[j]*ratio*ratio;
      return log_prior(at) - n*at - .5*fit/(value*value) + budget::log_parts(budget.prior, moved);
    };
    t = regular && fit > 0. ? budget::independent(physical, std::log(sd), .5*std::log(fit/m), 2.*m, rng) :
                              budget::slice(physical, std::log(sd), width, rng);
    next = std::exp(t);
    const double ratio = sd/next;
    for (std::size_t j = 0; j < k; ++j) if (s.open[j]) {
      s.f[j] *= ratio*ratio;
      for (double& d : s.delta[j]) d *= ratio;
    }
    for (double& e : lik.scaled.e) e *= ratio;
    sd = next;
    const double value = coordinate(std::log(sd));
    node->setValue(&value, 1, chain);
    rescale(lik, sd);
  }

  // The variance of each random half in the likelihood. It scales rows of
  // the covariance factors, so a step costs one factorization.
  void random_parts(unsigned int chain, jags::RNG& rng, const reduced::Plan& plan, budget::State& s, Likelihood& lik,
                    Vec& loading, double sd, bool backward) {
    const std::size_t k = budget.units.size();
    Vec beta(plan.p), state(plan.output()), trial;
    for (std::size_t c = 0; c < plan.p; ++c) beta[c] = lik.scaled.e[c]*sd;
    bool moved = false;
    for (std::size_t i = 0; i < k; ++i) {
      const std::size_t j = backward ? k - 1 - i : i;
      if (!budget.prior.units[j].random || !s.random_open[j]) continue;
      const budget::Radial prior = budget::conditional(budget.prior, s, j, false);
      const double y = .5*std::log(s.h[j]);
      const auto rescaled = [&](double at) {
        trial = loading;
        for (std::size_t c : budget.units[j].loadings) trial[c] *= std::exp(at - y);
      };
      double& width = widths[chain][j];
      const double next = budget::slice([&](double at) {
        const double value = std::exp(2.*at);
        if (!(value > 0. && std::isfinite(value))) return -budget::kInf;
        rescaled(at);
        reduced::reduce(plan, trial.data(), state.data());
        const double answer = prior(at) + reduced::log_density(plan, beta.data(), sd, state.data());
        return std::isnan(answer) ? -budget::kInf : answer;
      }, y, width, rng);
      if (adapt && steps[chain] < 5000) width += (3.*std::abs(next - y) - width)/std::min(100, steps[chain] + 5);
      rescaled(next);
      loading = trial;
      s.h[j] = std::exp(2.*next);
      moved = true;
    }
    if (!moved) return;
    reduced::reduce(plan, loading.data(), state.data());
    bind(plan, state, lik);
    rescale(lik, sd);
  }
};

}  // namespace

jags::Sampler* make_budget_sampler(jags::GraphView* view, ResolvedGroup group,
                                   const std::shared_ptr<std::vector<RecordPtr>>& collector) {
  if (!group.budget) throw std::runtime_error("Missing variance budget plan");
  return new BudgetSampler(view, std::move(group), collector);
}

}  // namespace bt
