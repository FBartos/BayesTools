// Joint updates of the coefficients, their gates and prior scales, an
// R-squared variance budget and the residual SD in the reduced Gaussian
// likelihood. The updates act on the standardized coefficients beta/sd.
//
// Coefficients with normal priors given their scales are integrated out for
// the updates of their gates and scales (normal_sweep.h). In a budget
// (budget_sweep.h) a fixed variance is either such a squared scale of one
// coefficient, or the squared length of the standardized coefficients, so
// the amounts, shares and directions of the graph follow from the state
// after each sweep. Coordinates that carry no
// information (the total of the Gamma amounts and the lengths of the normal
// vectors) are independent draws from their priors. Any other coefficient
// has a step of its own.
//
// Other likelihoods have this form given latent variables (latent_rows.h),
// which this sampler then also draws, with the shape parameter of the
// likelihood. For rare events and other extreme probabilities the latent
// variables carry much more information than the data, and the chain moves
// slowly. A second kind of update therefore runs the same
// sweep on a fixed quadratic approximation of the likelihood and accepts
// the result, group effects included, by the ratio of the likelihood to the
// approximation. A sweep runs forwards or backwards with equal probability,
// which makes this proposal reversible. Adaptation fits the approximation.
// The t law needs no such update.
//
// A likelihood can have a linear predictor for each of its parameters
// (row_families.h). Each has a sampler of its own, which updates it given all
// others. The innovations of the group effects are then in the graph. If the
// rows are Gaussian in the predictor given latent variables, these are drawn,
// a sweep integrates over the group effects, and new effects follow. If not,
// an approximation of the likelihood proposes: the entire predictor as above,
// its coefficients given the effects, and the effects of every group. The SDs
// and correlations then have steps given the innovations and given the
// effects themselves, and the coefficients also have one given the sums of
// fixed and group effects (Yu and Meng, 2011).
#include <distribution/Distribution.h>
#include <graph/DeterministicNode.h>
#include <graph/StochasticNode.h>
#include <rng/RNG.h>
#include <sampler/GraphView.h>
#include <sampler/Sampler.h>

#include "bt_sampler_runtime.h"
#include "latent_shape.h"
#include "nested_intercepts.h"
#include "row_updates.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace bt {

namespace {

using Vec = std::vector<double>;

struct ReducedSampler final : jags::Sampler {
  jags::GraphView* view;
  ResolvedGroup group;
  const ReducedPlanData& budget;
  bool adapt = true;
  bool nested_poisson = false;
  std::vector<RecordPtr> reports;
  // Per chain, of each random half and SD, the two steps of each correlation,
  // and the total. The two other forms of the likelihood of the loadings have
  // the first ones again.
  std::vector<Vec> widths;
  std::vector<int> steps;

  // The likelihood as a function of the loadings: with the group effects
  // integrated out, given their innovations, or given the effects.
  struct Loaded {
    std::size_t form;
    std::function<double(const Vec&)> value;
    std::function<void()> moved;
  };

  // The updates by an approximation of the likelihood
  struct Approximation {
    reduced::Surrogate surrogate;
    long next = 5, last = 0, fits = 0, tried = 0;
    double accepted = 0., rate = 0., probability = 0.;

    // Fit the next approximation to the current window. Short windows keep
    // the attempts of the earlier ones for the rate of acceptance.
    // MODEL AND ESTIMAND: ask the maintainer before changing them.
    // Record the decision in BayesToolsVerse (.agents/decisions/).
    //' Fitting the working likelihood
    //'
    //' @section Model and estimand of fitting the working likelihood:
    //' For fixed rows, estimate a quadratic proposal from one window of adaptation. Its
    //' acceptance rate helps choose the frequency of corrected proposals.
    //'
    //' @section Derivation:
    //' 1. Record the window length and fit `surrogate`. Once `tried` reaches ten, average
    //'    the conditional acceptance probabilities accumulated in `accepted`.
    //' 2. Reset only those counters so shorter windows still contribute decisions.
    //'
    //' @section What must not change:
    //' The working fit cannot replace the observed likelihood in the correction.
    //'
    //' @section Decisions:
    //' None recorded
    //'
    //' @section Checks:
    //' `tests/testthat/test-latent-sampler.R` and `tests/testthat/test-latent-rows.R`.
    //' @noRd
    void fit(const reduced::Rows& rows) {
      last = surrogate.count();
      surrogate.fit(rows);
      ++fits;
      if (tried < 10) return;
      rate = accepted/tried;
      tried = 0;
      accepted = 0.;
    }
  };
  Vec row_values;
  std::unique_ptr<reduced::RowLaw> row_law;
  std::vector<reduced::CountMemory> memories;   // per chain
  std::unique_ptr<ShapeStep> shape_step;
  std::unique_ptr<reduced::NestedIntercepts> nested;
  std::vector<Approximation> approximations;   // per chain, none for a t law
  // Nodes between each correlation and the loadings, in order of evaluation
  std::vector<std::vector<jags::DeterministicNode*>> paths;
  // One of several predictors
  Vec row_data;
  std::size_t parameter = 0;
  bool averaged = false;
  std::unique_ptr<reduced::Rows> own_rows;
  std::unique_ptr<rows::Effects> effects;
  std::vector<rows::Approximation> fits;   // per chain

  // The likelihood exp(-(b'P b - 2 b'h + C) / (2 sd^2)) / sd^n / |M|^(1/2)
  struct Likelihood {
    budget::Quadratic scaled;   // of b / sd
    Vec h;
    double C = 0., log_det = 0.;
  };

  // The state of the updates.
  struct Position {
    budget::State s;
    normal::State normal;
    Likelihood lik;
    Vec loading, table_state;
    Vec fractions;                     // shares within one random variance
    Vec direction;                     // slope loading row per unit SD
    std::vector<char> included;         // one gate per share
    Vec rounding;               // relative rounding of the loadings in the graph
    Vec spread;                 // log SDs of random effects in residual SDs
    std::vector<char> spread_open;
    Vec correlation;            // coordinates of the correlations
    double sd = 1.;
  };

  ReducedSampler(jags::GraphView* own, ResolvedGroup g, const jags::Graph& graph,
                 const std::shared_ptr<std::vector<RecordPtr>>& collector)
      : Sampler(own), view(own), group(std::move(g)), budget(*group.reduced) {
    Vec plan_values;
    if (budget.predictor) {
      budget.rows.read(0, row_values);
      plan_values.assign(row_values.begin() + reduced::kRows, row_values.end());
      plan_values.resize(reduced::Rows::plan_length(row_values.data(), row_values.size()));
    } else {
      budget.plan.read(0, plan_values);
    }
    const reduced::Plan plan(plan_values.data(), plan_values.size());
    if (plan.p != budget.beta.len || (!budget.predictor && (budget.state.len != plan.output() || budget.scale.len != 1)) ||
        budget.loading.len != std::max<std::size_t>(plan.loads, 1)) {
      throw std::runtime_error("The joint sampler does not match its Gaussian likelihood");
    }
    for (const CoefficientRef& own : budget.direct) if (own.column >= plan.p) throw std::runtime_error("Invalid design column");
    for (const CoefficientRef& own : budget.normal_refs.columns) if (own.column >= plan.p) throw std::runtime_error("Invalid design column");
    for (std::size_t j = 0; j < budget.units.size(); ++j) {
      for (std::size_t c : budget.prior.units[j].columns) if (c >= plan.p) throw std::runtime_error("Invalid budget column");
      for (std::size_t c : budget.prior.units[j].random_columns) if (c >= plan.p) throw std::runtime_error("Invalid budget column");
      for (std::size_t c : budget.units[j].loadings) if (c >= plan.loads) throw std::runtime_error("Invalid budget loading");
    }
    for (const SpreadRef& own : budget.spreads) for (std::size_t c : own.loadings) {
      if (c >= plan.loads) throw std::runtime_error("Invalid loading of a random effect");
    }
    for (const CorrelationRef& own : budget.correlations) {
      for (std::size_t c : own.loadings) if (c >= plan.loads) throw std::runtime_error("Invalid loading of a correlation");
      const std::vector<jags::StochasticNode*> node(1, group.entries[own.position].node);
      const jags::GraphView below(node, graph);
      const std::vector<jags::Node const*> loadings = budget.loading.subset->nodes();
      std::set<jags::Node const*> used(loadings.begin(), loadings.end());
      paths.emplace_back();
      for (auto child = below.deterministicChildren().rbegin(); child != below.deterministicChildren().rend(); ++child) {
        if (!used.count(*child)) continue;
        paths.back().insert(paths.back().begin(), *child);
        used.insert((*child)->parents().begin(), (*child)->parents().end());
      }
    }
    for (const jags::StochasticNode* child : view->stochasticChildren()) {
      const std::string& law = child->distribution()->name();
      if (law != (budget.predictor ? "dbtrows" : "dbtreduced") && law != "dbteffects" && !(law == "dbern" && !budget.table.empty())) {
        throw std::runtime_error("The prior of another parameter depends on a coordinate of the joint sampler");
      }
    }
    if (budget.predictor) own_predictor();
    if (budget.latent >= 0) {
      budget.rows.read(0, row_values);
      const reduced::Rows rows(row_values.data(), row_values.size());
      if (rows.p != plan.p || rows.K != plan.K || 2*rows.n != group.entries[budget.latent].node->length() ||
          static_cast<std::size_t>(budget.latent) + 1 != group.entries.size()) {
        throw std::runtime_error("The joint sampler does not match its latent variables");
      }
      if (budget.joint_beta) {
        if (rows.family != reduced::Family::kLogit || rows.terms.size() != 1 || rows.terms[0].axes != 1 ||
            rows.p != budget.units.size() || budget.normal_refs.columns.size() != 1 ||
            budget.normal_refs.columns[0].column != 0 || budget.normal_refs.columns[0].factor != 1. ||
            budget.normal_refs.innovation[0] || !budget.normal_refs.scales.empty() || !budget.direct.empty()) {
          throw std::runtime_error("The coefficient proposal needs a Bernoulli regression with a normal intercept");
        }
        for (const auto& unit : budget.prior.units) {
          if (unit.fixed && (unit.split() || unit.columns.size() != 1 || unit.map.size() != 1 || !unit.map[0])) {
            throw std::runtime_error("The coefficient proposal needs one coefficient per fixed unit");
          }
        }
      }
      if (budget.components.unit >= 0) {
        const auto& parts = budget.components;
        const std::size_t m = rows.terms.size();
        const auto& loadings = budget.units[parts.unit].loadings;
        if (m == 1) {
          if (rows.terms[0].axes != 2 || rows.terms[0].copies != 1 || !parts.sticks.empty() ||
              parts.gates.size() != 1 || loadings != std::vector<std::size_t>{1, 2} || !budget.correlations.empty()) {
            throw std::runtime_error("The random variance unit does not match the slope");
          }
        } else {
          if (m < 2 || m > 3 || parts.sticks.size() + 1 != m || (!parts.gates.empty() && parts.gates.size() != m) ||
              loadings.size() != m || budget.prior.units[parts.unit].fixed) {
            throw std::runtime_error("The random variance partition does not match the intercepts");
          }
          nested_poisson = rows.family == reduced::Family::kPoisson;
          nested = std::make_unique<reduced::NestedIntercepts>(rows);
          if (parts.exchange && (rows.family != reduced::Family::kNegBinomial || budget.shape < 0 ||
              rows.terms[nested->order.front()].groups != rows.n || parts.scale != 1. ||
              budget.normal_refs.columns.size() != 1 || budget.normal_refs.columns[0].column != 0 ||
              budget.normal_refs.columns[0].factor != 1. || budget.normal_refs.innovation[0])) {
            throw std::runtime_error("The dispersion exchange requires a row effect, an intercept and an inverse shape");
          }
        }
      }
      row_law = std::make_unique<reduced::RowLaw>(rows);
      memories.resize(jags::nchain(view));
      if (rows.family != reduced::Family::kStudent) approximations.resize(jags::nchain(view));
      const jags::Node* shape = budget.shape_value.subset->nodes().front();
      if (budget.shape >= 0) {
        shape_step = std::make_unique<ShapeStep>(group.entries[budget.shape].node, shape, graph, jags::nchain(view));
      } else if (!shape->isFixed()) {
        throw std::runtime_error("The joint sampler needs the shape of the likelihood");
      }
    }
    for (unsigned int c = 0; c < jags::nchain(view); ++c) {
      reports.push_back(std::make_shared<Record>(group.entries.front().id(), group.method, static_cast<int>(c),
                                                 static_cast<int>(group.entries.size())));
      if (collector) collector->push_back(reports.back());
      widths.emplace_back(3*(budget.units.size() + budget.spreads.size() + 2*budget.correlations.size()) + 1, 1.);
      steps.push_back(0);
    }
  }

  std::string name() const override { return qualified_method_name(group.ns_prefix, group.method); }
  bool isAdaptive() const override { return true; }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Freezing the working proposals
  //'
  //' @section Model and estimand of freezing the working proposals:
  //' At the end of adaptation, fix the mixture of the augmented and corrected moves in
  //' `ReducedSampler::latent_update()` for each chain.
  //'
  //' @section Derivation:
  //' 1. Finish the row and predictor caches. Use the last surrogate window if it has at
  //'    least twenty draws and is at least as long as its predecessor.
  //' 2. Set `probability` to `rate` divided by `rate` plus `information`. Each kernel
  //'    preserves the same posterior under the declared augmentation, so fixed mixture
  //'    weights need no additional ratio.
  //'
  //' @section What must not change:
  //' Do not fit a new working quadratic to retained draws.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-latent-sampler.R` and `tests/testthat/test-latent-rows.R`.
  //' @noRd
  void adaptOff() override {
    adapt = false;
    for (auto& own : memories) own.finish();
    for (auto& own : fits) own.finish();
    for (Approximation& own : approximations) {
      if (own.tried >= 10) own.rate = own.accepted/own.tried;
      // The last window replaces the one before unless it is much shorter.
      if (own.surrogate.count() >= std::max(20L, own.last)) own.fit(reduced::Rows(row_values.data(), row_values.size()));
      own.probability = own.rate/(own.rate + own.surrogate.information);
    }
  }
  bool checkAdaptation() const override { return true; }

  // A fraction and its complement from a coordinate, and back
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Primitive budget fractions
  //'
  //' @section Model and estimand of primitive budget fractions:
  //' An allocation probability and its complement determine the odds or the two sides of
  //' a partition in `bt_r2_budget()`.
  //'
  //' @section Derivation:
  //' 1. For an ordinary node return `x` and one minus `x`. For log odds \eqn{t}, evaluate
  //'    the two inverse logits at \eqn{t} and \eqn{-t}.
  //'
  //' @section What must not change:
  //' The small side must retain its own representation on the logit scale.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  std::pair<double, double> fraction(const Vec& x, std::size_t at) const {
    if (budget.logit[at]) return {1./(1. + std::exp(-x[at])), 1./(1. + std::exp(x[at]))};
    return {x[at], 1. - x[at]};
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Coordinates of a split
  //'
  //' @section Model and estimand of coordinates of a split:
  //' Given two positive amounts `part` and `rest`, encode the first share in the graph
  //' convention of `ReducedSampler::fraction()`.
  //'
  //' @section Derivation:
  //' 1. Divide by their sum for a direct node. Taking log odds cancels the sum and gives
  //'    the difference of the two logarithms.
  //'
  //' @section What must not change:
  //' Use the declared representation at `at`.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  double coordinate(double part, double rest, std::size_t at) const {
    return budget.logit[at] ? std::log(part) - std::log(rest) : part/(part + rest);
  }

  // The fractions of the fixed and the random half of a unit
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Fixed and random halves
  //'
  //' @section Model and estimand of fixed and random halves:
  //' A unit has a fixed amount, a random amount or both, conditional on its declared
  //' split.
  //'
  //' @section Derivation:
  //' 1. For two halves read the share and its complement. Otherwise give the whole unit
  //'    to its sole half.
  //'
  //' @section What must not change:
  //' A closed gate and an absent half have different priors.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  std::pair<double, double> halves(const Vec& x, std::size_t j) const {
    const budget::Unit& unit = budget.prior.units[j];
    if (unit.split()) return fraction(x, budget.units[j].share);
    return unit.fixed ? std::make_pair(1., 0.) : std::make_pair(0., 1.);
  }

  // Parts of the budget from the primitive coordinates, given the open
  // ones. False when a part is not a positive double, or when the graph
  // rounds the total or a share to one.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Reading an allocated variance
  //'
  //' @section Model and estimand of reading an allocated variance:
  //' Given primitive coordinates and gates in `bt_r2_budget()`, recover the positive
  //' fixed and random amounts whose joint log density is `log_parts()`. The other
  //' overload reads the normal coordinates for `normal::Sweep::run()`.
  //'
  //' @section Derivation:
  //' 1. Break successive sticks or divide Gamma amounts by their sum to get `part`. The
  //'    explained odds are `W`. Under redistribution normalize by the share of open units
  //'    when any are open.
  //' 2. Multiply `W` by each share and split by `halves`. With redistribution and only
  //'    one open half divide the unit by the fraction of that half first, so that the
  //'    open amount is the entire unit.
  //' 3. For the normal block combine base widths with active scale factors, whiten
  //'    correlated coordinates, zero closed columns and store standardized coefficients
  //'    `e` and latent coordinates.
  //'
  //' @section What must not change:
  //' A closed amount can remain positive. Return failure if the graph can no longer
  //' represent an amount.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  bool decode(const Vec& x, budget::State& s) const {
    const std::size_t k = budget.units.size();
    if (!k) return true;
    if (!(fraction(x, 0).first < 1.)) return false;
    for (std::size_t j = 0; j < k; ++j) {
      if (budget.prior.units[j].split() && !(halves(x, j).first < 1.)) return false;
    }
    Vec part(k, 1.);
    if (k > 1 && budget.sticks) {
      double rest = 1.;
      for (std::size_t j = 0; j + 1 < k; ++j) {
        const auto stick = fraction(x, 1 + j);
        part[j] = rest*stick.first;
        rest *= stick.second;
      }
      part[k-1] = rest;
    } else if (k > 1) {
      double total = 0.;
      for (std::size_t j = 0; j < k; ++j) total += x[1 + j];
      for (std::size_t j = 0; j < k; ++j) part[j] = x[1 + j]/total;
    }
    const auto explained = fraction(x, 0);
    double W = explained.first/explained.second;
    if (budget.prior.redistribute) {
      double open = 0.;
      for (std::size_t j = 0; j < k; ++j) {
        if (budget::in_use(s, j)) open += part[j];
      }
      if (open > 0.) W /= open;
    }
    s.f.assign(k, 0.);
    s.h.assign(k, 0.);
    for (std::size_t j = 0; j < k; ++j) {
      const budget::Unit& unit = budget.prior.units[j];
      double v = W*part[j];
      const auto half = halves(x, j);
      // The only open half has the amount of the unit.
      if (budget.prior.redistribute && unit.split() && !s.open[j] != !s.random_open[j]) v /= s.open[j] ? half.first : half.second;
      s.f[j] = v*half.first;
      s.h[j] = v*half.second;
      if ((unit.fixed && !(s.f[j] > 0.)) || (unit.random && !(s.h[j] > 0.)) || !std::isfinite(v)) return false;
    }
    return true;
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Restoring graph coordinates
  //'
  //' @section Model and estimand of restoring graph coordinates:
  //' Given a state in log variance and direction coordinates, reconstruct the primitives
  //' of `bt_r2_budget()` and the normal block, sampling nuisance coordinates from their
  //' conditional priors.
  //'
  //' @section Derivation:
  //' 1. Sum the unit amounts to get `W`. Encode the open total when redistributed.
  //'    Reconstruct the sticks from suffix sums or multiply fractions by a fresh
  //'    unit-rate Gamma total of shape `total_shape`, independent of Dirichlet shares.
  //' 2. Set each split from `f` and `h`. Conditional on a direction, an isotropic normal
  //'    radius has a chi law independent of the direction. Scale `delta` to a fresh
  //'    normal norm. Closed directions keep fresh prior coordinates.
  //' 3. The normal overload reverses scaling and whitening, restores gates and inverts
  //'    the scale powers. For closed columns restore the latent coordinates.
  //'
  //' @section What must not change:
  //' Restore each shared amount once. Do not retain a direction as though it had unit
  //' normal radius.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  void encode(const budget::State& s, Vec& x, jags::RNG& rng) const {
    const std::size_t k = budget.units.size();
    if (!k) return;
    Vec part(k);
    double W = 0.;
    for (std::size_t j = 0; j < k; ++j) W += part[j] = budget::amount(budget.prior, s, j);
    const double open = budget.prior.redistribute ? budget::open_total(budget.prior, s) : 0.;
    x[0] = coordinate(open > 0. ? open : W, 1., 0);
    if (k > 1 && budget.sticks) {
      double rest = 0.;
      for (std::size_t j = k; j-- > 0;) {
        if (j + 1 < k) x[1 + j] = coordinate(part[j], rest, 1 + j);
        rest += part[j];
      }
    } else if (k > 1) {
      const double total = std::exp(budget::log_gamma_draw(budget.prior.total_shape, rng));
      for (std::size_t j = 0; j < k; ++j) x[1 + j] = total*part[j]/W;
    }
    for (std::size_t j = 0; j < k; ++j) {
      const BudgetUnitRefs& refs = budget.units[j];
      if (refs.share >= 0) x[refs.share] = coordinate(s.f[j], s.h[j], refs.share);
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
  // digits in the shares that represent it, in proportion to its size. The
  // loadings of a new state are multiples of those that the graph had, so
  // that 'random' adds up the rounding of both states.
  bool consistent(const budget::State& s, const Vec& e, double sd, const Vec& beta, const Vec& loading, const Vec& graph, Vec& random) const {
    double W = 0.;
    for (std::size_t j = 0; j < budget.units.size(); ++j) W += s.f[j] + s.h[j];
    Vec fixed(e.size(), 1e-6);
    random.resize(loading.size(), 1e-6);
    for (std::size_t j = 0; j < budget.units.size(); ++j) {
      const double v = s.f[j] + s.h[j], lost = 1e-6 + 1e-14*(1. + W + W/v);
      for (std::size_t c : budget.prior.units[j].columns) fixed[c] = lost;
      for (std::size_t c : budget.prior.units[j].random_columns) fixed[c] = lost + 1e-14*v/s.h[j];
      for (std::size_t c : budget.units[j].loadings) random[c] += lost + 1e-14*v/s.h[j];
    }
    double largest = 0.;
    for (double x : e) largest = std::max(largest, std::abs(x)*sd);
    for (std::size_t c = 0; c < e.size(); ++c) {
      if (!(std::abs(e[c]*sd - beta[c]) <= fixed[c]*std::abs(beta[c]) + 1e-12*largest)) return false;
    }
    // The correlation of distant times can underflow and lose its digits.
    for (std::size_t c = 0; c < loading.size(); ++c) {
      if (!(std::abs(loading[c] - graph[c]) <= random[c]*std::abs(graph[c]) + 1e-300)) return false;
    }
    return true;
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Reduced likelihood coefficients
  //'
  //' @section Model and estimand of reduced likelihood coefficients:
  //' With the group innovations integrated out, the Gaussian log likelihood depends on
  //' physical coefficients \eqn{\beta} through \eqn{-(\beta^\top P\beta-2\beta^\top
  //' h+C)/(2s^2)}.
  //'
  //' @section Derivation:
  //' 1. Use `quadratic()` to unpack `P`, `h` and `C` in design coordinates. Retain the
  //'    log determinant in the final entry.
  //'
  //' @section What must not change:
  //' A change of loadings requires a fresh reduction.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  static void bind(const reduced::Plan& d, const Vec& state, Likelihood& lik) {
    lik.scaled.p = d.p;
    lik.C = reduced::quadratic(d, state.data(), lik.scaled.P, lik.h);
    lik.log_det = state[d.output() - 1];
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Standardized Gaussian score
  //'
  //' @section Model and estimand of standardized Gaussian score:
  //' For residual SD \eqn{s}, write \eqn{e=\beta/s} in the integrated Gaussian
  //' likelihood.
  //'
  //' @section Derivation:
  //' 1. Substitution leaves precision `P` unchanged and divides the physical linear score
  //'    `h` by `sd` to form `g`.
  //'
  //' @section What must not change:
  //' Start each rescaling from the physical score.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  static void rescale(Likelihood& lik, double sd) {
    lik.scaled.g = lik.h;
    for (double& g : lik.scaled.g) g /= sd;
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Conditional gate odds
  //'
  //' @section Model and estimand of conditional gate odds:
  //' At fixed values of all other indicators, recover prior log odds from the declared
  //' model weights or independent Bernoulli probabilities.
  //'
  //' @section Derivation:
  //' 1. Omit the changing bit when forming the table index. Divide the mass one stride
  //'    above that index by the mass at the index and take logs.
  //' 2. Use the stored odds for independent indicators. A forbidden state has zero mass.
  //'
  //' @section What must not change:
  //' Index the joint table by the other current gates, including prior moves in this
  //' sweep.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  template<class Refs>
  double log_odds(const Refs& refs, const Vec& table_state) const {
    if (refs.gate < 0 || refs.table_bit < 0) return refs.log_odds;
    std::size_t index = 0;
    for (std::size_t t = 0; t < table_state.size(); ++t) {
      if (static_cast<int>(t) != refs.table_bit && table_state[t] != 0.) index += budget.stride[t];
    }
    const double on = budget.table[index + budget.stride[refs.table_bit]], off = budget.table[index];
    if (!(on > 0.)) return -budget::kInf;
    return off > 0. ? std::log(on) - std::log(off) : budget::kInf;
  }

  // See read_cells() for the common log scale.
  bool cells() const { return !budget.normal_refs.scales.empty() && budget.normal_refs.scales.back().common; }
  // The common multiplier of the cells takes the place of a rescaled budget
  // unless other coefficients have squared lengths in it.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Common budget rescaling
  //'
  //' @section Model and estimand of common budget rescaling:
  //' The scale of all cell variances is a single coordinate of the normal block when all
  //' fixed allocations are cell scales.
  //'
  //' @section Derivation:
  //' 1. Use the common cell scale alone in that case. If directional coordinates also
  //'    exist or there are no cells, retain the budget rescaling step.
  //'
  //' @section What must not change:
  //' Cell scales and lengths of directional coefficients use different coordinates.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  bool rescales() const {
    return !cells() || std::any_of(budget.units.begin(), budget.units.end(), [](const BudgetUnitRefs& unit) { return !unit.coordinates.empty(); });
  }

  // The scales that are square roots of parts of the budget
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Allocations as normal scales
  //'
  //' @section Model and estimand of allocations as normal scales:
  //' At fixed budget amounts, a normal or Laplace cell uses the square root of its
  //' allocated variance as a scale.
  //'
  //' @section Derivation:
  //' 1. Set the log scale to half the logarithm of `f` or `h` and reset the common log
  //'    multiplier to zero.
  //'
  //' @section What must not change:
  //' The common multiplier must not count changes already included in the amounts.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  void read_cells(Position& now) const {
    for (std::size_t j = 0; j < budget.units.size(); ++j) {
      if (budget.units[j].cell >= 0) now.normal.log_scale[budget.units[j].cell] = .5*std::log(now.s.f[j]);
      if (budget.units[j].random_cell >= 0) now.normal.log_scale[budget.units[j].random_cell] = .5*std::log(now.s.h[j]);
    }
    if (cells()) now.normal.log_scale.back() = 0.;
  }

  // The coefficients with normal priors from their coordinates.
  // See decode() above for the normal block of the same state.
  void decode(const Vec& x, double sd, Position& now) const {
    normal::State& s = now.normal;
    Vec& e = now.lik.scaled.e;
    const NormalRefs& refs = budget.normal_refs;
    const normal::Prior& prior = budget.normal;
    const std::size_t p = refs.columns.size();
    Vec D(p), z(p, 0.);
    for (std::size_t c = 0; c < p; ++c) D[c] = prior.columns[c].base*(refs.columns[c].raw ? 1./sd : 1.);
    s.log_scale.assign(refs.scales.size(), 0.);
    read_cells(now);
    for (std::size_t k = 0; k < refs.scales.size(); ++k) if (!prior.scales[k].latent()) {
      if (refs.scales[k].position >= 0) s.log_scale[k] = refs.scales[k].power*std::log(x[refs.scales[k].position]);
      for (std::size_t c : prior.scales[k].columns) D[c] *= std::exp(s.log_scale[k]);
    }
    s.latent.assign(p, 0.);
    s.open.assign(refs.units.size(), 0);
    for (std::size_t j = 0; j < refs.units.size(); ++j) {
      s.open[j] = refs.units[j].gate < 0 || x[refs.units[j].gate] != 0.;
      if (s.open[j]) for (std::size_t c : prior.units[j].columns) z[c] = x[refs.columns[c].position];
    }
    if (!prior.gram.empty()) normal::whiten(prior.gram.data(), p, Vec(z).data(), z.data());
    for (std::size_t c = 0; c < p; ++c) {
      const CoefficientRef& own = refs.columns[c];
      const normal::Column& column = prior.columns[c];
      s.latent[c] = refs.innovation[c] ? x[own.position] : (own.factor*x[own.position] - column.mean)/column.base;
      e[own.column] = refs.innovation[c] ? std::copysign(D[c], own.factor)*z[c] : own.factor*z[c]*(own.raw ? 1./sd : 1.);
    }
  }

  // See encode() above for the inverse map and inactive coordinates.
  void encode(const normal::State& s, const Vec& e, double sd, Vec& x) const {
    const NormalRefs& refs = budget.normal_refs;
    const normal::Prior& prior = budget.normal;
    const std::size_t p = refs.columns.size();
    Vec D(p), z(p, 0.);
    for (std::size_t c = 0; c < p; ++c) D[c] = prior.columns[c].base*(refs.columns[c].raw ? 1./sd : 1.);
    for (std::size_t k = 0; k < refs.scales.size(); ++k) if (!prior.scales[k].latent()) {
      if (refs.scales[k].position >= 0) x[refs.scales[k].position] = std::exp(s.log_scale[k]/refs.scales[k].power);
      for (std::size_t c : prior.scales[k].columns) D[c] *= std::exp(s.log_scale[k]);
    }
    std::vector<char> open(p, 0);
    for (std::size_t j = 0; j < refs.units.size(); ++j) {
      if (refs.units[j].gate >= 0) x[refs.units[j].gate] = s.open[j];
      if (s.open[j]) for (std::size_t c : prior.units[j].columns) open[c] = 1;
    }
    for (std::size_t c = 0; c < p; ++c) if (open[c]) z[c] = e[refs.columns[c].column]/std::copysign(D[c], refs.columns[c].factor);
    if (!prior.gram.empty()) normal::color(prior.gram.data(), p, Vec(z).data(), z.data());
    for (std::size_t c = 0; c < p; ++c) {
      const CoefficientRef& own = refs.columns[c];
      const normal::Column& column = prior.columns[c];
      if (refs.innovation[c]) x[own.position] = open[c] ? z[c] : s.latent[c];
      else x[own.position] = open[c] ? e[own.column]*(own.raw ? sd : 1.)/own.factor : (column.mean + column.base*s.latent[c])/own.factor;
    }
  }

  // The state in the graph with the coordinates 'x', without the reduced
  // likelihood. 'owned' marks the coefficients with priors in residual SDs.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Initial state of a Gaussian sweep
  //'
  //' @section Model and estimand of initial state of a Gaussian sweep:
  //' Condition on graph coordinates, their gates and the residual SD. Reconstruct the
  //' coefficients in units of `sd` and the relative covariance factors for
  //' `bt_gaussian_sampler()`.
  //'
  //' @section Derivation:
  //' 1. Read gates before `ReducedSampler::decode()`. Normalize an open directional
  //'    coordinate to length \eqn{\sqrt f} and apply its unit map. Read other
  //'    coefficients from their primitives or the physical graph values.
  //' 2. For nested intercepts reconstruct the shares from successive sticks and validate
  //'    the resulting loading of every level. For a closed slope temporarily open its
  //'    gate to recover the full row including its correlation, then restore the graph.
  //' 3. Keep the group SDs in relative units and correlation coordinates in their
  //'    declared parametrization.
  //'
  //' @section What must not change:
  //' The declared state must reproduce the graph. A zero row alone cannot determine a
  //' closed slope direction.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  Position read(unsigned int chain, const Vec& x, double sd, std::vector<char>& owned) const {
    const std::size_t k = budget.units.size();
    Vec beta, loading;
    budget.beta.read(chain, beta);
    budget.loading.read(chain, loading);
    const std::size_t p = beta.size();
    Position now;
    budget::State& s = now.s;
    s.open.assign(k, 0);
    s.random_open.assign(k, 0);
    s.delta.assign(k, Vec());
    for (std::size_t j = 0; j < k; ++j) {
      const BudgetUnitRefs& refs = budget.units[j];
      s.open[j] = (refs.cell >= 0 || !refs.coordinates.empty()) && (refs.gate < 0 || x[refs.gate] != 0.);
      s.random_open[j] = refs.random_always;
      for (const NodeRef& gate : refs.random_gates) if (gate.read_scalar(chain) != 0.) s.random_open[j] = 1;
      if (refs.random_term >= 0) {
        const int gate = budget.normal_refs.units[refs.random_term].gate;
        s.random_open[j] = gate < 0 || x[gate] != 0.;
      }
    }
    if (!decode(x, s)) throw std::runtime_error("A variance component of the budget is not representable");
    Likelihood& lik = now.lik;
    now.sd = sd;
    lik.scaled.e.assign(p, 0.);
    owned.assign(p, 0);
    for (std::size_t j = 0; j < k; ++j) {
      const budget::Unit& unit = budget.prior.units[j];
      const BudgetUnitRefs& refs = budget.units[j];
      const std::size_t q = refs.coordinates.size(), m = unit.columns.size();
      s.delta[j].assign(q, 0.);
      if (refs.cell >= 0) continue;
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
    decode(x, sd, now);
    std::vector<char> known = owned;
    for (const std::vector<CoefficientRef>* group : {&budget.normal_refs.columns, &budget.direct}) for (const CoefficientRef& own : *group) {
      known[own.column] = 1;
      if (!own.raw) owned[own.column] = 1;
      if (group == &budget.direct) lik.scaled.e[own.column] = own.factor*own.value(x[own.position])*(own.raw ? 1./sd : 1.);
    }
    // The declaration must reproduce the coefficients of the graph.
    for (std::size_t c = 0; c < p; ++c) if (!known[c]) lik.scaled.e[c] = beta[c]/sd;
    now.rounding.clear();
    if (!consistent(s, lik.scaled.e, sd, beta, loading, loading, now.rounding))
      throw std::runtime_error("The joint sampler does not match its coefficients");
    now.loading = loading;
    if (budget.components.unit >= 0) {
      const auto& parts = budget.components;
      double rest = 1.;
      for (int at : parts.sticks) {
        const auto stick = fraction(x, at);
        now.fractions.push_back(rest*stick.first);
        rest *= stick.second;
      }
      now.fractions.push_back(rest);
      for (std::size_t j = 0; j < now.fractions.size(); ++j) {
        now.included.push_back(parts.gates.empty() || x[parts.gates[j]] != 0.);
        if (!nested) {
          // Keep the entire slope row, including its current correlation.
          // At a closed gate evaluate it once in the open graph.
          Vec active = loading;
          if (!now.included[j]) {
            Vec open = x;
            open[parts.gates[j]] = 1.;
            view->setValue(open, chain);
            budget.loading.read(chain, active);
            view->setValue(x, chain);
          }
          for (std::size_t c : budget.units[parts.unit].loadings) now.direction.push_back(active[c]/std::sqrt(s.h[parts.unit]));
          continue;
        }
        const double sd = now.included[j] ? parts.scale*std::sqrt(s.h[parts.unit]*now.fractions[j]) : 0.;
        if (!(now.fractions[j] > 0. && std::abs(sd - loading[j]) <= now.rounding[j]*sd)) {
          throw std::runtime_error("The random variance partition does not match the loadings");
        }
      }
    }
    for (const SpreadRef& own : budget.spreads) {
      now.spread.push_back(std::log(own.factor) + own.power*std::log(x[own.position]) - (own.raw ? std::log(sd) : 0.));
      now.spread_open.push_back(own.gate.empty() || own.gate.front().read_scalar(chain) != 0.);
    }
    for (const CorrelationRef& own : budget.correlations) now.correlation.push_back(x[own.position]);
    for (const NodeRef& gate : budget.table_gates) now.table_state.push_back(gate.read_scalar(chain));
    return now;
  }

  // Write the state into the coordinates 'x' and the graph. False for a state
  // outside the range of doubles, which is not a state of the graph.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Committing the Gaussian state
  //'
  //' @section Model and estimand of committing the Gaussian state:
  //' Given an updated `Position`, return one coherent posterior state in the graph
  //' coordinates read by `ReducedSampler::read()`.
  //'
  //' @section Derivation:
  //' 1. Call `ReducedSampler::encode()`. Convert the component fractions to suffix ratios
  //'    and record each gate. Invert all remaining coefficient and scale maps.
  //' 2. Check that the allocation decodes before changing the graph. Verify its
  //'    coefficients and loadings against the sampler state.
  //'
  //' @section What must not change:
  //' A failed encoding leaves the previous graph in use. Gate changes alone must not
  //' erase a share.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  bool write(unsigned int chain, Position& now, Vec& x, jags::RNG& rng) const {
    const double sd = now.sd;
    Vec proposal = x;
    encode(now.s, proposal, rng);
    if (budget.components.unit >= 0) {
      const auto& parts = budget.components;
      double rest = now.fractions.back();
      for (std::size_t j = parts.sticks.size(); j-- > 0;) {
        const int at = parts.sticks[j];
        proposal[at] = coordinate(now.fractions[j], rest, at);
        if (!(fraction(proposal, at).first < 1.)) return false;
        rest += now.fractions[j];
      }
      for (std::size_t j = 0; j < parts.gates.size(); ++j) proposal[parts.gates[j]] = now.included[j];
    }
    read_cells(now);
    encode(now.normal, now.lik.scaled.e, sd, proposal);
    for (const CoefficientRef& own : budget.direct) proposal[own.position] = own.inverse(now.lik.scaled.e[own.column]*(own.raw ? sd : 1.)/own.factor);
    for (std::size_t j = 0; j < budget.spreads.size(); ++j) {
      const SpreadRef& own = budget.spreads[j];
      proposal[own.position] = std::exp(own_log(own, now.spread[j], sd)/own.power);
    }
    for (std::size_t j = 0; j < budget.correlations.size(); ++j) proposal[budget.correlations[j].position] = now.correlation[j];
    if (budget.sd >= 0) proposal[budget.sd] = coordinate(std::log(sd));
    budget::State check = now.s;
    if (!decode(proposal, check)) return false;
    x.swap(proposal);
    view->setValue(x, chain);
    // Every other coefficient and loading is a constant of these updates.
    Vec beta, moved;
    budget.beta.read(chain, beta);
    budget.loading.read(chain, moved);
    if (!consistent(now.s, now.lik.scaled.e, sd, beta, now.loading, moved, now.rounding))
      throw std::runtime_error("The joint sampler does not own its coefficients and random effects");
    return true;
  }

  void record(unsigned int chain, const budget::Counts& counts) {
    Record& report = *reports[chain];
    if (adapt) ++steps[chain];
    if (adapt) { report.warm += static_cast<int>(counts.proposed); report.warmAccepted += static_cast<int>(counts.accepted); }
    else { report.proposed += static_cast<int>(counts.proposed); report.accepted += static_cast<int>(counts.accepted); }
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Conditional Gaussian sampler
  //'
  //' @section Model and estimand of conditional Gaussian sampler:
  //' Given all nodes outside the declared group, preserve the posterior of
  //' `bt_gaussian_sampler()`. The graph contains physical coefficients or their
  //' determining coordinates and may also contain an augmentation.
  //'
  //' @section Derivation:
  //' 1. Delegate separate predictors to `predictor_update()`. Otherwise read the current
  //'    graph and bind its integrated quadratic. Apply the fixed adaptation schedule when
  //'    relevant.
  //' 2. Run the requested number of Gaussian sweeps or augmented updates. Store the new
  //'    row weights, linear terms and shape with the parameters.
  //' 3. Write all coordinates together or restore the original state when the new graph
  //'    cannot be encoded.
  //'
  //' @section What must not change:
  //' Read the latent rows in the same order used to build the plan. The likelihood of the
  //' first sweep already contains the current row weights.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  void update(unsigned int chain, jags::RNG* rng) override {
    if (budget.predictor) return predictor_update(chain, *rng);
    Vec plan_values, x(view->length()), state;
    budget.plan.read(chain, plan_values);
    reduced::Plan plan(plan_values.data(), plan_values.size());
    view->getValue(x, chain);
    if (adapt && nested_poisson) adapt_partition(chain, *rng, x);
    budget.state.read(chain, state);
    const double sd = budget.scale.read_scalar(chain);
    if (!(sd > 0. && std::isfinite(sd))) throw std::runtime_error("Invalid residual SD");
    std::vector<char> owned;
    Position now = read(chain, x, sd, owned);
    bind(plan, state, now.lik);
    rescale(now.lik, sd);

    budget::Counts counts;
    Latent latent;
    if (budget.latent >= 0) latent.shape.shape = budget.shape_value.read_scalar(chain);
    if (budget.shape >= 0) latent.shape.coordinate = x[budget.shape];
    if (nested) latent.rows.assign(x.begin() + budget.latent, x.end());
    for (int i = 0; i < budget.sweeps; ++i) {
      if (budget.latent < 0) sweep(chain, *rng, plan, now, owned, i, false, counts);
      else latent_update(chain, *rng, plan, plan_values, now, owned, i, latent, counts);
    }

    Vec next = x;
    if (budget.latent >= 0) std::copy(latent.rows.begin(), latent.rows.end(), next.begin() + budget.latent);
    if (budget.shape >= 0) next[budget.shape] = latent.shape.coordinate;
    if (write(chain, now, next, *rng)) record(chain, counts);
    else view->setValue(x, chain);
  }

  // ---- One of several predictors ----

  void own_predictor() {
    budget.data.read(0, row_data);
    own_rows = std::make_unique<reduced::Rows>(row_values.data(), row_values.size());
    effects = std::make_unique<rows::Effects>(*own_rows);
    const rows::Data data(row_data.data(), row_data.size());
    const double* own = std::find(data.source, data.source + data.m, static_cast<double>(budget.predictor));
    parameter = static_cast<std::size_t>(own - data.source);
    if (parameter == data.m || own_rows->n != data.n || budget.linear.len < budget.predictor*data.n || (own_rows->K > 0) != (budget.effects >= 0) ||
        (budget.effects >= 0 && (group.entries[budget.effects].node->length() != own_rows->K ||
                                 static_cast<std::size_t>(budget.effects) + 1 != group.entries.size()))) {
      throw std::runtime_error("The joint sampler does not match its linear predictor");
    }
    // The average of the SDs of the rows is the unit of the mean.
    averaged = parameter == 0 && data.m > 1 && data.averaged(1);
    if (budget.sd >= 0 && !averaged) throw std::runtime_error("The joint sampler does not match its linear predictor");
    // The other parameters are constants of the updates.
    std::set<const jags::Node*> below(view->deterministicChildren().begin(), view->deterministicChildren().end());
    const auto nodes = budget.linear.subset->allnodes();
    bool other = false;
    for (std::size_t i = 0; i < nodes.size(); ++i) other = other || (i/data.n + 1 != budget.predictor && below.count(nodes[i]));
    const auto scalars = budget.scalar.subset->allnodes();
    // but for those that this sampler draws
    const auto owned = [&](std::size_t s) {
      for (std::size_t k = 0; k < budget.thresholds.size(); ++k) if (data.source[k + 2] == -static_cast<double>(s)) return true;
      for (const auto& own : budget.positive) if (own.scalar == s) return true;
      return budget.sd >= 0 && averaged && s == 1;
    };
    for (std::size_t s = 0; s < scalars.size(); ++s) other = other || (below.count(scalars[s]) && !owned(s + 1));
    for (const auto& own : budget.positive) other = other || own.scalar > scalars.size();
    if (!budget.thresholds.empty() && (!data.cumulative() || budget.thresholds.size() + 2 != data.m)) other = true;
    if (other) throw std::runtime_error("Another parameter of the likelihood depends on a coordinate of the joint sampler");
    fits.resize(jags::nchain(view));
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' One distributional predictor
  //'
  //' @section Model and estimand of one distributional predictor:
  //' Condition on the values of all other predictors in `bt_rows()` and update
  //' coefficients, innovations and the assigned scalar parameters.
  //'
  //' @section Derivation:
  //' 1. Gather the other row parameters into `target` and extract this predictor as
  //'    `eta`. For an averaged scale its exponential supplies the residual unit.
  //' 2. Apply `gaussian_update()` when conditionally quadratic or `approximate_update()`
  //'    otherwise. Follow with the assigned threshold and positive scalar updates.
  //'
  //' @section What must not change:
  //' Each update sees the values accepted by its predecessors. Another predictor cannot
  //' change through these coordinates.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
  //' @noRd
  void predictor_update(unsigned int chain, jags::RNG& rng) {
    const rows::Data data(row_data.data(), row_data.size());
    Vec x(view->length()), linear, scalar, all;
    view->getValue(x, chain);
    budget.linear.read(chain, linear);
    budget.scalar.read(chain, scalar);
    data.gather(linear.data(), linear.size(), scalar.data(), scalar.size(), all);
    rows::Conditional target(data, parameter, std::move(all), scalar[0]);
    double sd = averaged ? std::exp(scalar[0]) : 1.;
    const auto first = linear.begin() + static_cast<std::ptrdiff_t>((budget.predictor - 1)*data.n);
    Vec eta(first, first + static_cast<std::ptrdiff_t>(data.n));
    budget::Counts counts;
    for (int i = 0; i < budget.sweeps; ++i) {
      if (target.gaussian()) gaussian_update(chain, rng, target, x, eta, sd, i, counts);
      else approximate_update(chain, rng, target, x, eta, i, counts);
      if (!budget.thresholds.empty()) threshold_steps(chain, rng, target, x, eta);
      if (!budget.positive.empty()) positive_steps(chain, rng, data, target, x, eta);
    }
    view->setValue(x, chain);
    record(chain, counts);
  }

  // Slice steps of the logarithms of the positive parameters without a
  // predictor. A precision or shape can have its posterior over many orders of
  // magnitude.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Positive scalar conditional
  //'
  //' @section Model and estimand of positive scalar conditional:
  //' Given the linear predictors and remaining parameters, a positive scalar is a power
  //' of its graph coordinate. Target its prior times the full row likelihood.
  //'
  //' @section Derivation:
  //' 1. Slice its logarithm `u` using `ReducedSampler::log_density()` for the transformed
  //'    prior and `target.sum` at the proposed scalar.
  //' 2. Write the inverse power transform and keep the accepted value in the row target.
  //'
  //' @section What must not change:
  //' Refresh each scalar before the next conditional.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
  //' @noRd
  void positive_steps(unsigned int chain, jags::RNG& rng, const rows::Data& data, rows::Conditional& target, Vec& x, const Vec& eta) {
    for (const auto& own : budget.positive) {
      const double* found = std::find(data.source, data.source + data.m, -static_cast<double>(own.scalar));
      const std::size_t j = static_cast<std::size_t>(found - data.source);
      const double at = budget::slice([&](double u) {
        const double prior = log_density(own.position, own.power, chain, u);
        if (!(prior > -budget::kInf)) return -budget::kInf;
        target.set(j, u);
        return prior + target.sum(eta);
      }, own.power*std::log(x[own.position]), 2., rng);
      target.set(j, at);
      x[own.position] = std::exp(at/own.power);
      view->setValue(x, chain);
    }
  }

  // Slice steps of the thresholds of ordered categories: of each one, of all
  // together, and of all with the effects of a term that absorb their change
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Ordered threshold conditionals
  //'
  //' @section Model and estimand of ordered threshold conditionals:
  //' Given the other regression parameters, a cumulative link uses differences between
  //' ordered thresholds and `eta`. Preserve the threshold priors, normal innovation law
  //' and observed category likelihood.
  //'
  //' @section Derivation:
  //' 1. Slice each coordinate at fixed others using the full likelihood, then slice a
  //'    common translation `shift` against the product of priors and shifted likelihood.
  //' 2. When a group spans the intercept, translate its contribution and all thresholds
  //'    by the same amount. The likelihood cancels. `effects->innovations` computes the
  //'    required innovations, whose log density adds minus half their squared norm.
  //' 3. Both translations have unit Jacobian. Write the new innovations and predictor
  //'    with the thresholds.
  //'
  //' @section What must not change:
  //' Only an intercept direction spanned by the term can absorb a constant shift.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
  //' @noRd
  void threshold_steps(unsigned int chain, jags::RNG& rng, rows::Conditional& target, Vec& x, Vec& eta) {
    const std::vector<int>& at = budget.thresholds;
    const std::size_t count = at.size();
    view->setValue(x, chain);
    const auto set = [&](std::size_t k, double value) {
      x[at[k]] = value;
      target.set(k + 2, value);
    };
    Vec from(count);
    // A step of the size of the interval that has most of the likelihood
    const double width = 4./std::sqrt(static_cast<double>(own_rows->n));
    for (std::size_t k = 0; k < count; ++k) {
      const double value = budget::slice([&](double value) {
        const double prior = log_density_at(at[k], chain, value);
        if (!(prior > -budget::kInf)) return -budget::kInf;
        target.set(k + 2, value);
        return prior + target.sum(eta);
      }, x[at[k]], width, rng);
      set(k, value);
      view->setValue(x, chain);
    }
    const auto prior = [&](double shift) {
      double sum = 0.;
      for (std::size_t k = 0; k < count && sum > -budget::kInf; ++k) sum += log_density_at(at[k], chain, from[k] + shift);
      return sum;
    };
    const auto move = [&](const std::function<double(double)>& rest, double size) {
      for (std::size_t k = 0; k < count; ++k) from[k] = x[at[k]];
      const double shift = budget::slice([&](double c) {
        const double sum = prior(c);
        return sum > -budget::kInf ? sum + rest(c) : sum;
      }, 0., size, rng);
      for (std::size_t k = 0; k < count; ++k) set(k, from[k] + shift);
      return shift;
    };
    move([&](double c) {
      for (std::size_t k = 0; k < count; ++k) target.set(k + 2, from[k] + c);
      return target.sum(eta);
    }, width);
    view->setValue(x, chain);
    // The effects of a term can absorb the shift when the first column of the
    // design is an intercept.
    bool intercept = own_rows->K > 0;
    for (std::size_t i = 0; i < own_rows->n && intercept; ++i) intercept = own_rows->X[i*own_rows->p] == 1.;
    if (intercept) {
      std::vector<char> owned;
      const Position now = read(chain, x, 1., owned);
      const std::vector<Vec> factors = effects->factors(now.loading);
      Vec beta = now.lik.scaled.e;
      for (std::size_t b = 0; b < effects->terms(); ++b) {
        if (!effects->spans(b)) continue;
        const Vec z = innovations(x);
        const rows::Effects::Centered part = effects->center(b, factors[b], beta, z);
        if (std::find(part.columns.begin(), part.columns.end(), std::size_t(0)) == part.columns.end()) continue;
        Vec next = z;
        const double before = beta[0], slope = part.slope();
        const double shift = move([&](double c) {
          beta[0] = before - c;
          effects->innovations(b, part, beta, next);
          double sum = 0.;
          for (double value : next) sum -= .5*value*value;
          return sum;
        }, slope > 0. ? 2./std::sqrt(slope) : 1.);
        beta[0] = before - shift;
        effects->innovations(b, part, beta, next);
        beta[0] = before;
        keep_innovations(next, x);
        for (double& value : eta) value += shift;
      }
    }
    view->setValue(x, chain);
  }

  // The predictor of a state given the innovations 'z'
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Predictor from innovations
  //'
  //' @section Model and estimand of predictor from innovations:
  //' For the separate predictor with unit reference scale, group innovations `z` are
  //' independent standard normals before observing the data.
  //'
  //' @section Derivation:
  //' 1. `linear_predictor()` adds the offset, the fixed design times `e` and the grouped
  //'    design times the loaded innovations.
  //'
  //' @section What must not change:
  //' Use the actual factor, including zero rows.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
  //' @noRd
  void predict(const reduced::Rows& d, const Position& now, const Vec& z, Vec& eta) const {
    reduced::linear_predictor(d, now.lik.scaled.e.data(), 1., now.loading.data(), z.data(), eta);
  }
  // See predict() for the innovations stored at the end of the group.
  Vec innovations(const Vec& x) const {
    return budget.effects < 0 ? Vec() : Vec(x.begin() + budget.effects, x.end());
  }
  // See predict() for the order of the innovations.
  void keep_innovations(const Vec& z, Vec& x) const {
    if (budget.effects >= 0) std::copy(z.begin(), z.end(), x.begin() + budget.effects);
  }

  // The likelihood of quadratic rows at the loadings of a state
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Working Gaussian reduction
  //'
  //' @section Model and estimand of working Gaussian reduction:
  //' Given weights `w`, linear terms `k` and relative loadings, the working kernel is
  //' \eqn{\exp(k^\top\eta-\sum_i w_i\eta_i^2/2)} at unit scale.
  //'
  //' @section Derivation:
  //' 1. `weigh()` collects row products. `reduce()` integrates the normal group
  //'    innovations. Bind the resulting precision and score and express them in the
  //'    current residual units.
  //'
  //' @section What must not change:
  //' Supply the offset appropriate to the effects being held fixed.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
  //' @noRd
  static void condition(const reduced::Rows& d, const Vec& k, const Vec& w, Vec& plan_values, Position& now) {
    plan_values.resize(d.length);
    reduced::weigh(d, k.data(), w.data(), plan_values.data());
    const reduced::Plan plan(plan_values.data(), plan_values.size());
    Vec state(plan.output());
    reduced::reduce(plan, now.loading.data(), state.data());
    bind(plan, state, now.lik);
    rescale(now.lik, now.sd);
  }

  // 'sd' is the unit of the random effects, of the rows and possibly of the
  // coefficients.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Gaussian conditional predictor
  //'
  //' @section Model and estimand of Gaussian conditional predictor:
  //' Given the other predictors, update a conditionally Gaussian predictor with its group
  //' innovations marginalized, then restore the innovations.
  //'
  //' @section Derivation:
  //' 1. Draw any augmentation in `gaussian_rows`. For averaged scale multiply both `k`
  //'    and `w` by the squared SD because the reduced density divides the quadratic by
  //'    that quantity.
  //' 2. Sweep the reduced posterior. If the SD changes, translate the reference log scale
  //'    by the difference in log SDs.
  //' 3. For each gate evaluate both integrated likelihoods. Draw innovations using the
  //'    final coefficients and loading matrix and recompute the predictor.
  //'
  //' @section What must not change:
  //' Do not condition gate probabilities on stale innovations.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
  //' @noRd
  void gaussian_update(unsigned int chain, jags::RNG& rng, rows::Conditional& target, Vec& x, Vec& eta, double& sd, int index,
                       budget::Counts& counts) {
    const reduced::Rows& d = *own_rows;
    Vec k, w, plan_values, z(d.K);
    target.gaussian_rows(eta, k, w, rng);
    if (averaged) for (std::size_t i = 0; i < d.n; ++i) {
      k[i] *= sd*sd;
      w[i] *= sd*sd;
    }
    std::vector<char> owned;
    Position now = read(chain, x, sd, owned);
    condition(d, k, w, plan_values, now);
    const reduced::Plan plan(plan_values.data(), plan_values.size());
    sweep(chain, rng, plan, now, owned, index, false, counts);
    if (!write(chain, now, x, rng)) {
      view->setValue(x, chain);
    } else if (now.sd != sd) {
      target.shift(1, std::log(now.sd) - std::log(sd));
      sd = now.sd;
    }
    Vec state(plan.output()), beta, loading;
    gate_steps(chain, rng, x, budget.gates, [&] {
      budget.beta.read(chain, beta);
      budget.loading.read(chain, loading);
      reduced::reduce(plan, loading.data(), state.data());
      return reduced::log_density(plan, beta.data(), sd, state.data());
    });
    budget.beta.read(chain, beta);
    budget.loading.read(chain, loading);
    if (d.K) reduced::draw_effects(plan, beta.data(), sd, loading.data(), [&rng] { return rng.normal(); }, z.data());
    reduced::linear_predictor(d, beta.data(), sd, loading.data(), z.data(), eta);
    keep_innovations(z, x);
  }

  // The prior density of all coordinates of the graph but the innovations
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Prior score of a group state
  //'
  //' @section Model and estimand of prior score of a group state:
  //' For a gate proposal, the prior weight includes every sampled coordinate other than
  //' group innovations and all attached prior constraints.
  //'
  //' @section Derivation:
  //' 1. Sum node log priors except `budget.effects`. Add stochastic child log factors
  //'    other than the observed row likelihood.
  //'
  //' @section What must not change:
  //' The gate move supplies the likelihood and any innovation contribution separately.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
  //' @noRd
  double log_prior(unsigned int chain) const {
    double sum = 0.;
    for (std::size_t i = 0; i < group.entries.size(); ++i) {
      if (static_cast<int>(i) != budget.effects) sum += group.entries[i].node->logDensity(chain, jags::PDF_PRIOR);
    }
    for (const jags::StochasticNode* child : view->stochasticChildren()) {
      if (child->distribution()->name() != "dbtrows") sum += child->logDensity(chain, jags::PDF_PRIOR);
    }
    return sum;
  }

  // The gates of random effects from their conditional probabilities
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Exact conditional inclusion
  //'
  //' @section Model and estimand of exact conditional inclusion:
  //' For each specified binary gate, condition on the other coordinates, with the
  //' supplied likelihood integrating the associated innovations.
  //'
  //' @section Derivation:
  //' 1. Write both states in turn. Add `ReducedSampler::log_prior()` to the supplied log
  //'    likelihood for every allowed state.
  //' 2. Subtract the larger log weight and draw proportionally to the two masses. Store
  //'    the result before evaluating the next gate.
  //'
  //' @section What must not change:
  //' Keep joint prior weights. A zero-mass state cannot win against a finite state.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
  //' @noRd
  void gate_steps(unsigned int chain, jags::RNG& rng, Vec& x, const std::vector<int>& gates,
                  const std::function<double()>& likelihood) {
    for (int at : gates) {
      double value[2];
      const double before = x[at];
      for (int state : {0, 1}) {
        x[at] = state;
        view->setValue(x, chain);
        value[state] = log_prior(chain);
        if (value[state] > -budget::kInf) value[state] += likelihood();
        if (std::isnan(value[state])) value[state] = -budget::kInf;
      }
      const double top = std::max(value[0], value[1]);
      x[at] = !std::isfinite(top) ? before : rng.uniform()*(1. + std::exp(std::min(value[0], value[1]) - top)) < 1. ? value[1] == top : value[1] != top;
      view->setValue(x, chain);
    }
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Corrected predictor sweep
  //'
  //' @section Model and estimand of corrected predictor sweep:
  //' Given all other predictors, maintain the actual row posterior using a fitted
  //' Gaussian working kernel with the same prior. The working proposal can integrate
  //' effects, condition on innovations or condition on sums of fixed and group effects.
  //'
  //' @section Derivation:
  //' 1. With integrated effects run the working sweep in either order with equal
  //'    probability and draw new innovations from its conditional. At fixed innovations
  //'    move their contribution into the offset. At fixed sums include the induced
  //'    Gaussian precision and back-transform the innovations.
  //' 2. Each working kernel is reversible via the mixture with its adjoint. The reverse
  //'    to forward proposal ratio cancels the working posterior ratio. Accept by the
  //'    difference of `excess`, the actual log likelihood less the working one.
  //' 3. Follow with conditional coefficient, innovation, loading and gate moves. Update
  //'    the fitted approximation only in adaptation.
  //'
  //' @section What must not change:
  //' Recompute the original predictor before each decision. Keep the previous graph on
  //' rejection.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
  //' @noRd
  void approximate_update(unsigned int chain, jags::RNG& rng, const rows::Conditional& target, Vec& x, Vec& eta, int index,
                          budget::Counts& counts) {
    const reduced::Rows& d = *own_rows;
    rows::Approximation& own = fits[chain];
    if (!own.ready()) own.add(target, eta);
    Vec z = innovations(x), plan_values, next, next_z(d.K);
    std::vector<char> owned;
    Position now = read(chain, x, 1., owned);
    const auto decide = [&](Position& moved, bool all) {
      const double change = own.excess(target, next) - own.excess(target, eta);
      ++counts.proposed;
      if (std::log(rng.uniform()) < change) {
        Vec trial = x;
        if (all) keep_innovations(next_z, trial);
        if (write(chain, moved, trial, rng)) {
          ++counts.accepted;
          x.swap(trial);
          eta.swap(next);
          if (all) z.swap(next_z);
          now = read(chain, x, 1., owned);
          return;
        }
      }
      view->setValue(x, chain);
    };
    // The coefficients given the innovations, or given the sums of the effects
    // of term b and the part of the fixed ones that they can absorb
    const auto coefficients_given = [&](std::size_t b) {
      const bool centered = b < effects->terms();
      Position moved = now, none = now;
      std::fill(none.lik.scaled.e.begin(), none.lik.scaled.e.end(), 0.);
      Vec offset;
      predict(d, none, z, offset);
      reduced::Rows fixed = d;
      fixed.offset = offset.data();
      std::fill(moved.loading.begin(), moved.loading.end(), 0.);
      condition(fixed, own.linear(target, eta, rng), own.w, plan_values, moved);
      rows::Effects::Centered part;
      if (centered) {
        part = effects->center(b, effects->factors(now.loading)[b], now.lik.scaled.e, z);
        if (part.columns.empty()) return;
        effects->condition(b, part, now.lik.scaled.e, moved.lik.scaled.P, moved.lik.h);
        rescale(moved.lik, 1.);
      }
      const reduced::Plan plan(plan_values.data(), plan_values.size());
      sweep(chain, rng, plan, moved, owned, index, rng.uniform() < .5, counts, false);
      next_z = z;
      if (centered) effects->innovations(b, part, moved.lik.scaled.e, next_z);
      moved.loading = now.loading;
      predict(d, moved, next_z, next);
      decide(moved, centered);
    };
    if (d.K) {
      Position moved = now;
      condition(d, own.linear(target, eta, rng), own.w, plan_values, moved);
      const reduced::Plan plan(plan_values.data(), plan_values.size());
      sweep(chain, rng, plan, moved, owned, index, rng.uniform() < .5, counts);
      reduced::draw_effects(plan, moved.lik.scaled.e.data(), 1., moved.loading.data(), [&rng] { return rng.normal(); }, next_z.data());
      predict(d, moved, next_z, next);
      decide(moved, true);
    }
    coefficients_given(effects->terms());
    for (std::size_t b = 0; b < effects->terms(); ++b) if (effects->spans(b)) coefficients_given(b);
    // The likelihood can be flatter than its approximation, as that of a large
    // shape is. These steps then move the chain through the tail.
    coefficient_slices(chain, rng, target, own.w, x, eta);
    now = read(chain, x, 1., owned);
    if (d.K) {
      effects->update(effects->factors(now.loading), own, target, z, eta, rng);
      if (target.averaged()) {
        const std::vector<Vec> factors = effects->factors(now.loading);
        for (std::size_t b = 0; b < effects->terms(); ++b) effects->refresh(b, effects->level(b, factors[b]), z, rng);
        predict(d, now, z, eta);
      }
      keep_innovations(z, x);
      next = eta;
      loading_steps(chain, rng, target, now, z, next);
      Vec trial = x;
      keep_innovations(z, trial);
      if (write(chain, now, trial, rng)) {
        x.swap(trial);
        eta.swap(next);
      } else {
        view->setValue(x, chain);
      }
      gate_proposals(chain, rng, target, x, eta);
    }
    if (adapt) own.add(target, eta);
  }

  // Slice steps of single coordinates of the coefficients given the
  // innovations. A coefficient is proportional to its coordinate or to a
  // function of it. Under a joint
  // prior a coordinate moves several coefficients, all linearly, and the
  // coefficients of the graph at another value give the direction.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Single coefficient given innovations
  //'
  //' @section Model and estimand of single coefficient given innovations:
  //' At fixed innovations and remaining coordinates the predictor is affine along a
  //' scalar coefficient or its declared link coordinate.
  //'
  //' @section Derivation:
  //' 1. Obtain `slope` by scaling its column or differencing the joint linear map at two
  //'    primitive values. Compute the working curvature \eqn{\sum_i
  //'    w_i\,\mathrm{slope}_i^2} to set the slice width.
  //' 2. For each candidate evaluate `coefficient_density()` and the full likelihood at
  //'    the translated predictor. Invert the link after sampling.
  //'
  //' @section What must not change:
  //' The approximation sets the width only. A correlated coordinate can move several
  //' design columns.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
  //' @noRd
  void coefficient_slices(unsigned int chain, jags::RNG& rng, const rows::Conditional& target, const Vec& w, Vec& x, Vec& eta) {
    const reduced::Rows& d = *own_rows;
    Vec beta, moved, slope(d.n), next(d.n);
    const bool joint = !budget.normal.gram.empty();
    for (const std::vector<CoefficientRef>* group : {&budget.normal_refs.columns, &budget.direct}) for (const CoefficientRef& own : *group) {
      double at = own.value(x[own.position]);
      const double before = at;
      view->setValue(x, chain);
      budget.beta.read(chain, beta);
      const bool linked = own.link != CoefficientRef::kIdentity;
      if (!linked && (at == 0. || beta[own.column] == 0.)) continue;
      std::fill(slope.begin(), slope.end(), 0.);
      const auto add = [&](std::size_t column, double factor) {
        if (factor != 0.) for (std::size_t i = 0; i < d.n; ++i) slope[i] += d.X[i*d.p + column]*factor;
      };
      if (joint && group == &budget.normal_refs.columns) {
        x[own.position] = before + std::copysign(1., before);
        view->setValue(x, chain);
        budget.beta.read(chain, moved);
        for (std::size_t c = 0; c < d.p; ++c) add(c, (moved[c] - beta[c])/(x[own.position] - before));
        x[own.position] = before;
        view->setValue(x, chain);
      } else {
        add(own.column, linked ? own.factor : beta[own.column]/before);
      }
      double curvature = 0.;
      for (std::size_t i = 0; i < d.n; ++i) curvature += w[i]*slope[i]*slope[i];
      const auto move = [&](double value) {
        for (std::size_t i = 0; i < d.n; ++i) next[i] = eta[i] + slope[i]*(value - before);
      };
      at = budget::slice([&](double value) {
        const double prior = coefficient_density(own, chain, value);
        if (!(prior > -budget::kInf)) return -budget::kInf;
        move(value);
        return prior + target.sum(next);
      }, before, curvature > 0. ? 3./std::sqrt(curvature) : 1., rng);
      move(at);
      x[own.position] = own.inverse(at);
      eta.swap(next);
    }
    view->setValue(x, chain);
  }

  // The SDs and correlations given the innovations and given the effects
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Two conditionings for the loadings
  //'
  //' @section Model and estimand of two conditionings for the loadings:
  //' At fixed coefficients, covariance parameters determine the transformation from
  //' standard innovations to group effects. Update their posterior in two coordinate
  //' systems.
  //'
  //' @section Derivation:
  //' 1. At fixed `z` the normal prior is constant. Evaluate `target.sum` at each changed
  //'    loading.
  //' 2. At fixed effects the row likelihood is constant. Solve for `next_z` and evaluate
  //'    the effect density with its change of volume via `effects->log_prior`. Skip that
  //'    conditioning if the factor cannot preserve the effects.
  //' 3. For each conditioning update correlations and scales, committing the predictor or
  //'    innovations as required.
  //'
  //' @section What must not change:
  //' Only use the centered density where the effect map is supported.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
  //' @noRd
  void loading_steps(unsigned int chain, jags::RNG& rng, const rows::Conditional& target, Position& now, Vec& z, Vec& eta) {
    const reduced::Rows& d = *own_rows;
    Vec next, next_z;
    const Loaded innovation = {1, [&](const Vec& loading) {
      reduced::linear_predictor(d, now.lik.scaled.e.data(), 1., loading.data(), z.data(), next);
      return target.sum(next);
    }, [&] { predict(d, now, z, eta); }};
    std::vector<Vec> factors = effects->factors(now.loading);
    const Loaded effect = {2, [&](const Vec& loading) {
      const std::vector<Vec> to = effects->factors(loading);
      if (!effects->keeps(factors, to)) return -budget::kInf;
      effects->keep(factors, to, z, next_z);
      return effects->log_prior(to, next_z);
    }, [&] {
      const std::vector<Vec> to = effects->factors(now.loading);
      effects->keep(factors, to, z, next_z);
      z.swap(next_z);
      factors = to;
    }};
    for (const Loaded* form : {&innovation, &effect}) {
      if (form == &effect && !effects->keeps(factors, factors)) continue;
      for (std::size_t j = 0; j < budget.correlations.size(); ++j) correlation_step(chain, rng, now, j, *form);
      random_steps(chain, rng, now, false, *form);
      factors = effects->factors(now.loading);
    }
  }

  // The gates of random effects, with new innovations for the terms whose
  // loadings change
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Random term gate proposals
  //'
  //' @section Model and estimand of random term gate proposals:
  //' For a binary gate, update the gate and innovations of terms whose factors change,
  //' conditional on the remaining terms and coefficients.
  //'
  //' @section Derivation:
  //' 1. A deterministic flip is its own reverse. Evaluate the prior score of each graph
  //'    and build each predictor excluding every changing term.
  //' 2. For each changed term evaluate the old innovation in the reverse proposal or
  //'    generate the new one. Add the normal log prior less the proposal log density
  //'    returned by `propose`.
  //' 3. Add the actual row log likelihood. The difference of the two scores is the log
  //'    Metropolis ratio. Accept the new gate, innovations and predictor together or
  //'    restore them all.
  //'
  //' @section What must not change:
  //' Both directions must use the same set of affected terms. Do not include an affected
  //' term in its own proposal offset.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
  //' @noRd
  void gate_proposals(unsigned int chain, jags::RNG& rng, const rows::Conditional& target, Vec& x, Vec& eta) {
    const reduced::Rows& d = *own_rows;
    Vec beta[2], loading[2], z[2], linear[2];
    for (int at : budget.gates) {
      const int before = x[at] != 0.;
      double value[2];
      for (int state : {before, 1 - before}) {
        x[at] = state;
        view->setValue(x, chain);
        budget.beta.read(chain, beta[state]);
        budget.loading.read(chain, loading[state]);
        value[state] = log_prior(chain);
      }
      const int after = 1 - before;
      bool accept = false;
      if (value[after] > -budget::kInf) {
        const std::vector<Vec> factors[2] = {effects->factors(loading[0]), effects->factors(loading[1])};
        z[before] = z[after] = innovations(x);
        for (int state : {before, after}) {
          // The predictor without the terms that change
          Vec none = z[state];
          for (std::size_t b = 0; b < d.terms.size(); ++b) if (factors[0][b] != factors[1][b]) {
            const reduced::RowTerm& t = d.terms[b];
            std::fill(none.begin() + static_cast<std::ptrdiff_t>(t.first), none.begin() + static_cast<std::ptrdiff_t>(t.first + t.axes*t.groups), 0.);
          }
          Vec base;
          reduced::linear_predictor(d, beta[state].data(), 1., loading[state].data(), none.data(), base);
          for (std::size_t b = 0; b < d.terms.size(); ++b) if (factors[0][b] != factors[1][b]) {
            value[state] += effects->propose(b, factors[state][b], base, target, state == after, z[state], rng);
          }
          reduced::linear_predictor(d, beta[state].data(), 1., loading[state].data(), z[state].data(), linear[state]);
          value[state] += target.sum(linear[state]);
        }
        accept = std::log(rng.uniform()) < value[after] - value[before];
      }
      x[at] = accept ? after : before;
      if (accept) {
        keep_innovations(z[after], x);
        eta.swap(linear[after]);
      }
      view->setValue(x, chain);
    }
  }

  // All updates of the budget in the likelihood that 'plan' reduces.
  // 'backward' runs the time reversal of the same steps.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Forward and backward Gaussian sweeps
  //'
  //' @section Model and estimand of forward and backward Gaussian sweeps:
  //' Condition on a reduced Gaussian quadratic and all undeclared nodes. Preserve the
  //' joint prior times this likelihood in standardized coefficients and relative
  //' variances.
  //'
  //' @section Derivation:
  //' 1. Update fixed directions and gates with `update_fixed()`, refresh unused halves,
  //'    redistribute closed amounts with `refresh_closed()` and apply `budget::rescale()`
  //'    when eligible.
  //' 2. Update the conditionally normal block, direct coefficients and any residual
  //'    scale. Move the correlations and variances when the effects are integrated.
  //' 3. A reversed proposal has no residual SD step. Reverse both the order of the blocks
  //'    and the order inside each block, taking the adjoint of the composition. Equal
  //'    mixing with its adjoint gives the working proposal in `latent_update()`.
  //'
  //' @section What must not change:
  //' The assigned component variance must have just one owner. Reversing the outer order
  //' alone does not reverse a multilevel proposal.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  void sweep(unsigned int chain, jags::RNG& rng, const reduced::Plan& plan, Position& now, const std::vector<char>& owned,
             int index, bool backward, budget::Counts& counts, bool effects = true) {
    const std::size_t k = budget.units.size();
    budget::State& s = now.s;
    budget::Workspace work;
    const auto unit_steps = [&](std::size_t j) {
      const budget::Unit& unit = budget.prior.units[j];
      const BudgetUnitRefs& refs = budget.units[j];
      const auto fixed = [&] {
        if (!refs.coordinates.empty()) {
          budget::update_fixed(budget.prior, s, j, log_odds(refs, now.table_state), now.lik.scaled, rng, work, counts, backward);
          if (refs.table_bit >= 0) now.table_state[refs.table_bit] = s.open[j];
        } else if (unit.fixed && refs.cell < 0) {
          budget::refresh_half(budget.prior, s, j, true, rng, work);
        }
      };
      if (!backward) fixed();
      if (unit.random && refs.random_cell < 0 && !s.random_open[j]) budget::refresh_half(budget.prior, s, j, false, rng, work);
      if (backward) fixed();
    };
    const auto normal_steps = [&] {
      if (!budget.normal.columns.empty()) coefficients(chain, rng, now, backward);
    };
    const auto direct_steps = [&] {
      const std::size_t count = budget.direct.size();
      for (std::size_t i = 0; i < count; ++i) coefficient(chain, rng, budget.direct[backward ? count - 1 - i : i], now.lik, now.sd);
    };
    const bool random = effects && (index == 0 || k > 1);
    if (backward) {
      if (budget.sd >= 0) throw std::logic_error("A reversed sweep has no update of the residual SD");
      if (random) random_parts(chain, rng, plan, now, true);
      if (effects) for (std::size_t j = budget.correlations.size(); j-- > 0;) correlation(chain, rng, plan, now, j);
      direct_steps();
      normal_steps();
      if (k > 1 && rescales()) budget::rescale(budget.prior, s, now.lik.scaled, rng);
      if (k) budget::refresh_closed(budget.prior, s, rng, work);
      for (std::size_t j = k; j-- > 0;) unit_steps(j);
      return;
    }
    for (std::size_t j = 0; j < k; ++j) unit_steps(j);
    if (k) budget::refresh_closed(budget.prior, s, rng, work);
    if (k > 1 && rescales()) budget::rescale(budget.prior, s, now.lik.scaled, rng);
    normal_steps();
    direct_steps();
    if (budget.sd >= 0) scale(chain, rng, now, owned, static_cast<double>(plan.n));
    if (effects) for (std::size_t j = 0; j < budget.correlations.size(); ++j) correlation(chain, rng, plan, now, j);
    if (random) random_parts(chain, rng, plan, now, false);
  }

  // The reduced sampler owns the sticks and gates, so their ordinary
  // one-coordinate updates also run here during Poisson adaptation.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Poisson shares during adaptation
  //'
  //' @section Model and estimand of Poisson shares during adaptation:
  //' Given the augmented Gaussian rows, the shared variance and the other graph
  //' coordinates, the nested intercepts have a uniform Dirichlet partition, with
  //' compulsory or independent fair indicators. Preserve their conditional posterior
  //' while the ordinary `random_steps()` update owns the total.
  //'
  //' @section Derivation:
  //' 1. With \eqn{m} components the independent `sticks` have laws
  //'    \eqn{B_j\sim\mathrm{Beta}(1,m-j)}. Each is a direct graph coordinate. Slice its
  //'    full conditional on the open unit interval using `logFullConditional`. No change
  //'    of variable is needed.
  //' 2. At each `gate` evaluate both graph states. `gate_steps()` combines the graph
  //'    prior and the integrated likelihood, so the odds equal the ratio of the two
  //'    conditional masses.
  //' 3. Each scalar kernel satisfies conditional balance. Their ordered composition
  //'    preserves the target and is used only before the Gaussian update, outside its
  //'    Metropolis proposal.
  //'
  //' @section What must not change:
  //' The sticks and gates need their own updates until the joint step takes over. The
  //' schedule depends only on the family, structure and adaptation phase.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `maths/checks/variance-components.py` and
  //' `tests/testthat/test-variance-components.R`.
  //' @noRd
  void adapt_partition(unsigned int chain, jags::RNG& rng, Vec& x) {
    for (int at : budget.components.sticks) {
      x[at] = budget::slice([&](double value) {
        if (!(value > 0. && value < 1.)) return -budget::kInf;
        x[at] = value;
        view->setValue(x, chain);
        return view->logFullConditional(chain);
      }, x[at], 1., rng);
      view->setValue(x, chain);
    }
    gate_steps(chain, rng, x, budget.components.gates, [&] { return view->logLikelihood(chain); });
  }

  // Use the ordinary scale slice at fixed shares and gates while fitting
  // the Poisson approximation. Switch before burn-in, even with zero adaptation.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Schedule for the random variance
  //'
  //' @section Model and estimand of schedule for the random variance:
  //' Condition on the sampler declaration and the phase of a run of
  //' `bt_gaussian_sampler()`. For nested Poisson intercepts both updates target the same
  //' allocation given the augmented rows.
  //'
  //' @section Derivation:
  //' 1. During adaptation `random_steps()` moves the shared amount and
  //'    `adapt_partition()` moves the relative shares and gates.
  //' 2. After `adaptOff()`, including when adaptation has length zero, `component_step()`
  //'    moves the separate amounts. Use it throughout for other component declarations.
  //'
  //' @section What must not change:
  //' The same choice must govern the forward and backward proposals. Do not select a
  //' kernel from the observed counts or current variances.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `maths/checks/variance-components.py` and
  //' `tests/testthat/test-variance-components.R`.
  //' @noRd
  bool update_components() const {
    return budget.components.unit >= 0 && !(adapt && nested_poisson);
  }

  // A slice of a log variance, marginal over an optional fair gate,
  // followed by the gate conditional on this variance. Together these
  // form one reversible step, including when the gate starts closed.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Log variance and optional indicator
  //'
  //' @section Model and estimand of log variance and optional indicator:
  //' At fixed coefficients, other amounts and Gaussian rows, let \eqn{v_i>0} be
  //' `amounts`, \eqn{h=\sum_i v_i} the random half in `log_parts()`, and \eqn{L_j(gv_j)}
  //' the likelihood integrated over group effects. The shares have a uniform Dirichlet
  //' prior. The indicator \eqn{g} is compulsory or independently fair. Target the joint
  //' conditional of \eqn{(\log v_j,g)}.
  //'
  //' @section Derivation:
  //' 1. Changing \eqn{(h,v_1/h,\ldots,v_{m-1}/h)} to amounts has absolute determinant
  //'    \eqn{h^{m-1}}. Thus the density in log amounts is that in \eqn{\log h} times
  //'    \eqn{\prod_i v_i/h^m}. The loop adds the log fractions. For one slope the factor
  //'    is one, even when a fixed half shares its unit.
  //' 2. Evaluate `closed` at zero loading, retaining the positive amount in the prior.
  //'    Slice the log amount against this prior times \eqn{L_j(v_j)+L_j(0)} for a fair
  //'    gate, or just \eqn{L_j(v_j)} when compulsory.
  //' 3. Recompute `odds` at the accepted amount and draw the gate with probability
  //'    \eqn{L_j(v_j)/(L_j(v_j)+L_j(0))}. If \eqn{K} balances the marginal \eqn{m(x)},
  //'    the forward flow is \eqn{m(x)K(x,dy)p(g\mid x)p(g'\mid y)}. Swapping the
  //'    endpoints leaves this unchanged.
  //'
  //' @section What must not change:
  //' A rejected open trial contributes zero likelihood to that branch only. The balance
  //' argument applies where both endpoints can be evaluated. Retain the prior mass of a
  //' closed amount.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `maths/checks/variance-components.py` and
  //' `tests/testthat/test-variance-components.R`.
  //' @noRd
  template<class Score>
  bool component_slice(jags::RNG& rng, Position& now, Vec& amounts, std::size_t j, const Score& score) const {
    const auto& parts = budget.components;
    const bool gated = !parts.gates.empty();
    const double closed = gated ? score(0.) : -budget::kInf;
    double& total = now.s.h[parts.unit];
    const double original = amounts[j], start = std::log(original);
    double odds = 0.;
    const auto density = [&](double at) {
      amounts[j] = at == start ? original : std::exp(at);
      total = 0.;
      for (double v : amounts) total += v;
      if (!(amounts[j] > 0. && std::isfinite(total))) return -budget::kInf;
      // log_parts is in log(total). Uniform Dirichlet fractions and
      // the change to individual log amounts contribute prod(v/total).
      double prior = budget::log_parts(budget.prior, now.s);
      for (double v : amounts) prior += std::log(v/total);
      const double open = score(amounts[j]);
      if (!gated || closed == -budget::kInf) {
        odds = budget::kInf;
        return prior + open;
      }
      odds = open - closed;
      return prior + std::max(open, closed) + std::log1p(std::exp(-std::abs(odds)));
    };
    const double accepted = budget::slice(density, start, .9, rng);
    density(accepted);
    return !gated || rng.uniform() < 1./(1. + std::exp(-odds));
  }

  // The effects are integrated out here and drawn afterwards. The
  // reverse sweep in a corrected proposal visits components in reverse
  // order and needs the new Gaussian likelihood for its coefficient steps.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Integrated intercept and slope moves
  //'
  //' @section Model and estimand of integrated intercept and slope moves:
  //' Given a Gaussian row kernel with linear terms `k` and weights `w`, fixed
  //' coefficients, correlation and other budget halves, integrate independent standard
  //' normal innovations over all groups. Update either the nested intercept amounts or
  //' one gated slope amount by `component_slice()`.
  //'
  //' @section Derivation:
  //' 1. For intercepts use \eqn{v_j=h\,\mathrm{fractions}_j}. A present intercept
  //'    contributes variance \eqn{\mathrm{scale}^2v_j}.
  //'    `NestedIntercepts::Score::eliminate()` integrates children first. Within a slice,
  //'    constants below the changing level cancel.
  //' 2. For a slope, `direction` is the complete open loading row divided by \eqn{\sqrt
  //'    h}, evaluated from the graph even at a closed start. Multiplying it by \eqn{\sqrt
  //'    v} or zero preserves its correlation with the intercept whenever present.
  //'    `integrated()` supplies the Gaussian likelihood with that row replaced.
  //' 3. Each amount and indicator step is reversible by marginal slicing and conditional
  //'    sampling. The adjoint of the sequence visits the levels in reverse order. Store
  //'    the sum and fractions, including closed components. Refresh the reduced quadratic
  //'    before a backward sweep uses the changed loadings.
  //' 4. As in `integrated()`, keep the current likelihood but give a changed loading no
  //'    acceptable density if the precision is unresolved. For the tree this tests the
  //'    product of the surviving fractions on each path. This numerical rejection does
  //'    not replace a precision by a floor.
  //'
  //' @section What must not change:
  //' Conditional balance is an exact-arithmetic statement. A start outside numerical
  //' resolution can move back in without a representable reverse trial. The ordinary
  //' slope update shares this limitation at extreme grouped logistic trial counts.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `maths/checks/variance-components.py` and
  //' `tests/testthat/test-variance-components.R`.
  //' @noRd
  void component_step(jags::RNG& rng, const reduced::Rows& rows, const reduced::Plan& plan,
                      const double* k, const double* w, Position& now, bool backward) const {
    const auto& parts = budget.components;
    auto& h = now.s.h[parts.unit];
    if (!nested) {
      // As in the ordinary scale slice, bound proposed loadings and keep
      // the starting likelihood valid even for very large counts.
      const auto gaussian = integrated(plan, now, true);
      const double initial = h;
      Vec amounts{h}, load = now.loading;
      const auto set = [&](double variance) {
        for (std::size_t i = 0; i < now.direction.size(); ++i) load[i+1] = now.direction[i]*std::sqrt(variance);
      };
      now.included[0] = component_slice(rng, now, amounts, 0, [&](double v) {
        if (now.included[0] && v == initial) return gaussian.value(now.loading);
        set(v);
        return gaussian.value(load);
      });
      set(now.included[0] ? h : 0.);
      now.loading = std::move(load);
      now.s.random_open[parts.unit] = now.included[0];
      if (backward) gaussian.moved();
      return;
    }
    Vec amounts = now.fractions;
    for (double& value : amounts) value *= h;
    reduced::NestedIntercepts::Score score(*nested, rows, k, w, now.lik.scaled.e, now.loading);
    const std::size_t m = amounts.size();
    for (std::size_t i = 0; i < m; ++i) {
      const std::size_t level = backward ? m - 1 - i : i;
      const std::size_t j = nested->order[level];
      score.prepare(level);
      const auto scaled = [&](double v) { return parts.scale*parts.scale*v; };
      // Compare in amount coordinates before taking a square root.
      const double initial = now.included[j] ? amounts[j] : 0.;
      now.included[j] = component_slice(rng, now, amounts, j, [&](double v) {
        return score(level, scaled(v), v != initial);
      });
      const double variance = now.included[j] ? scaled(amounts[j]) : 0.;
      score.keep(level, variance);
      now.loading[j] = std::sqrt(variance);
    }
    for (std::size_t j = 0; j < m; ++j) now.fractions[j] = amounts[j]/h;
    now.s.random_open[parts.unit] = std::any_of(now.included.begin(), now.included.end(), [](char open) { return open; });
    if (backward) integrated(plan, now, false).moved();
  }

  // The weights of all rows followed by their linear terms, and the shape
  struct Latent {
    Vec rows;
    ShapeStep::Value shape = {1., 1.};
  };

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Latent rows and a corrected Gaussian proposal
  //'
  //' @section Model and estimand of latent rows and a corrected Gaussian proposal:
  //' For the model of `bt_latent_gaussian()`, target the joint posterior of parameters
  //' and group innovations given the observations. With rows augmented, the likelihood in
  //' the predictor is proportional to \eqn{\exp(k^\top\eta-\eta^\top W\eta/2)}. The
  //' alternate proposal uses a frozen quadratic in place of the true row likelihood.
  //'
  //' @section Derivation:
  //' 1. For the augmented step run `ReducedSampler::sweep()` and the declared
  //'    `component_step()` or `joint_coefficients()` with effects integrated out. Restore
  //'    the innovations from their Gaussian conditional and form `eta`.
  //' 2. For the alternate step first restore the current effects from the augmented
  //'    conditional. Under the working quadratic, the adjoint of a sweep followed by
  //'    component updates is the reverse component sequence followed by the reversed
  //'    sweep. Mixing these orders equally gives a reversible kernel on the integrated
  //'    parameters.
  //' 3. Drawing `next_effects` from the working conditional supplies the new conditional
  //'    density in the forward flow and the old one in reverse. The joint proposal ratio
  //'    is therefore the old working posterior divided by the new. Common priors cancel,
  //'    leaving `change` equal to the difference of `excess`, the true log likelihood
  //'    less the working quadratic. Accept with probability
  //'    \eqn{\min(1,\exp(\mathrm{change}))}.
  //' 4. With the row augmentation marginalized, apply the optional `stretch()`,
  //'    `ShapeStep::draw()` and `dispersion()` before refreshing all latent rows. Fit the
  //'    working quadratic only during adaptation.
  //'
  //' @section What must not change:
  //' The joint coefficient move belongs only to the augmented branch. The likelihood
  //' correction covers the surrogate proposal, not approximation errors in the row
  //' augmentation or unrepresentable trials.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `maths/checks/variance-components.py` and
  //' `tests/testthat/test-variance-components.R`.
  //' @noRd
  void latent_update(unsigned int chain, jags::RNG& rng, reduced::Plan& plan, Vec& plan_values, Position& now,
                     const std::vector<char>& owned, int index, Latent& latent, budget::Counts& counts) {
    const reduced::Rows rows(row_values.data(), row_values.size());
    const bool approximate = !approximations.empty();
    reduced::Shape shape(latent.shape.shape);
    Vec effects(rows.K), eta, state(plan.output()), beta(rows.p);
    const auto predictor = [&](const reduced::Plan& at, const Position& x, Vec& z, Vec& out) {
      for (std::size_t c = 0; c < rows.p; ++c) beta[c] = x.sd*x.lik.scaled.e[c];
      if (rows.K) reduced::draw_effects(at, beta.data(), x.sd, x.loading.data(), [&rng] { return rng.normal(); }, z.data());
      reduced::linear_predictor(rows, beta.data(), x.sd, x.loading.data(), z.data(), out);
    };
    if (index > 0) {
      reduced::weigh(rows, latent.rows.data() + rows.n, latent.rows.data(), plan_values.data());
      plan = reduced::Plan(plan_values.data(), plan_values.size());
      reduced::reduce(plan, now.loading.data(), state.data());
      bind(plan, state, now.lik);
      rescale(now.lik, now.sd);
    }
    const double probability = !approximate || !approximations[chain].surrogate.ready() ? 0. :
                               adapt ? .5 : approximations[chain].probability;
    if (probability > 0. && rng.uniform() < probability) {
      Approximation& own = approximations[chain];
      predictor(plan, now, effects, eta);
      Vec values(rows.length), next, next_effects(rows.K);
      reduced::weigh(rows, own.surrogate.k.data(), own.surrogate.w.data(), values.data());
      const reduced::Plan approximation(values.data(), values.size());
      Position moved = now;
      reduced::reduce(approximation, moved.loading.data(), state.data());
      bind(approximation, state, moved.lik);
      rescale(moved.lik, 1.);
      const bool reverse = rng.uniform() < .5;
      if (update_components() && reverse) component_step(rng, rows, approximation, own.surrogate.k.data(), own.surrogate.w.data(), moved, true);
      sweep(chain, rng, approximation, moved, owned, index, reverse, counts);
      if (update_components() && !reverse) component_step(rng, rows, approximation, own.surrogate.k.data(), own.surrogate.w.data(), moved, false);
      predictor(approximation, moved, next_effects, next);
      const double change = own.surrogate.excess(rows, next, shape) - own.surrogate.excess(rows, eta, shape);
      ++own.tried;
      own.accepted += std::min(1., std::exp(change));
      if (std::log(rng.uniform()) < change) {
        now = std::move(moved);
        eta.swap(next);
        effects.swap(next_effects);
      }
    } else {
      sweep(chain, rng, plan, now, owned, index, false, counts);
      if (update_components()) component_step(rng, rows, plan, latent.rows.data() + rows.n, latent.rows.data(), now, false);
      if (budget.joint_beta) joint_coefficients(chain, rng, plan, now, state);
      predictor(plan, now, effects, eta);
    }
    // Each evaluation passes over all rows, and the other updates suffice for
    // moderate predictors.
    if (approximate && !budget.units.empty() && rng.uniform() < .25) stretch(chain, rng, rows, shape, now, effects, eta);
    if (shape_step) {
      latent.shape = shape_step->draw(chain, rows, eta, now.sd, adapt, rng);
      if (budget.components.exchange) dispersion(chain, rng, rows, now, effects, eta, latent.shape);
      shape = reduced::Shape(latent.shape.shape);
    }
    latent.rows.resize(2*rows.n);
    row_law->draw(rows, eta.data(), now.sd, shape, latent.rows.data(), latent.rows.data() + rows.n, rng, memories[chain], adapt);
    if (!adapt || !approximate) return;
    Approximation& own = approximations[chain];
    own.surrogate.add(rows, eta, shape, latent.rows.data());
    if (own.surrogate.count() < own.next) return;
    // Each window fits the approximation of the next one. An approximation
    // moves a distant chain by about one step of Newton's method, so that ten
    // short windows come first. Later windows double their length.
    // The kinds of updates share the iterations in proportion to their
    // expected rates: acceptance and relative information.
    own.fit(rows);
    own.next = own.fits < 10 ? 5 : own.fits == 10 ? 25 : 2*own.next;
  }

  // In a Bernoulli regression with a single random intercept, the
  // integrated likelihood often couples all the active coefficients.
  // Propose them jointly from that Gaussian likelihood times N(0, 25 I).
  // The likelihood cancels. Use the actual priors in the acceptance step.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Bernoulli coefficient proposal
  //'
  //' @section Model and estimand of Bernoulli coefficient proposal:
  //' Given Bernoulli logit augmentation and one random-intercept variance, integrate all
  //' group effects. For a single model with one coefficient per directional fixed unit,
  //' target the intercept and fixed coefficients with log likelihood \eqn{g^\top b-b^\top
  //' P b/2}, the direct normal intercept prior and the declared budget.
  //'
  //' @section Derivation:
  //' 1. On `active` columns factor \eqn{LL^\top=P+I/25}. Solving against `g` and
  //'    independent normal noise gives \eqn{b'=L^{-\top}(L^{-1}g+z)}. This independent
  //'    proposal has density proportional to likelihood times \eqn{\exp(-b^\top b/50)}.
  //' 2. For multiplier \eqn{M_j}, `delta` is \eqn{b_j/M_j} and `f` its square. Each sign
  //'    has mass one half and \eqn{|d\log f_j/db_j|=2/|b_j|}. Thus the log density in
  //'    coefficient coordinates adds \eqn{-\sum_{j>0}\log|b_j|} to `log_parts()` and the
  //'    intercept log prior.
  //' 3. Multiply the target ratio by \eqn{q(b)/q(b')}. The likelihood cancels. `change`
  //'    adds the prior difference, \eqn{(\|b'\|^2-\|b\|^2)/50} and
  //'    \eqn{\sum_{j>0}\log|b_j/b'_j|}. Accept with the smaller of one and its
  //'    exponential. The reverse flow has the same minimum of the two weighted proposal
  //'    densities.
  //'
  //' @section What must not change:
  //' The normal proposal precision is auxiliary. Keep the actual intercept prior and the
  //' Jacobian for every slope. A vector-valued direction has a different volume element.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `maths/checks/variance-components.py` and
  //' `tests/testthat/test-variance-components.R`.
  //' @noRd
  void joint_coefficients(unsigned int chain, jags::RNG& rng, const reduced::Plan& plan, Position& now, Vec& state) const {
    reduced::reduce(plan, now.loading.data(), state.data());
    bind(plan, state, now.lik);
    rescale(now.lik, 1.);
    auto& q = now.lik.scaled;
    std::vector<std::size_t> active{0}, units;
    for (std::size_t j = 0; j < now.s.open.size(); ++j) if (now.s.open[j]) {
      active.push_back(budget.prior.units[j].columns.front());
      units.push_back(j);
    }
    const std::size_t p = active.size();
    Vec L(p*p), b(p);
    for (std::size_t j = 0; j < p; ++j) {
      b[j] = q.g[active[j]];
      for (std::size_t i = 0; i < p; ++i) L[i + p*j] = q.P[active[i] + q.p*active[j]];
      L[j + p*j] += .04;
    }
    normal::cholesky(L, p);
    normal::forward(L, p, b.data());
    for (double& value : b) value += rng.normal();
    normal::backward(L, p, b.data());
    const int intercept = budget.normal_refs.columns.front().position;
    double change = log_density_at(intercept, chain, b[0]) - log_density_at(intercept, chain, q.e[0]);
    auto next = now.s;
    for (std::size_t i = 0; i < p; ++i) {
      const double old = q.e[active[i]];
      change += .02*(b[i]*b[i] - old*old);
      if (!i) continue;
      const auto j = units[i-1];
      if (!b[i]) return;
      const double delta = b[i]/budget.prior.units[j].map.front();
      next.delta[j][0] = delta;
      next.f[j] = delta*delta;
      // |d log(f)/d beta| = 2/|beta| and the two signs are equiprobable.
      change += std::log(std::abs(old/b[i]));
    }
    change += budget::log_parts(budget.prior, next) - budget::log_parts(budget.prior, now.s);
    if (!(std::log(rng.uniform()) < change)) return;
    now.s = std::move(next);
    for (std::size_t i = 0; i < p; ++i) q.e[active[i]] = b[i];
  }

  // Exchange the two sources of overdispersion at fixed F = phi + gate*v.
  // phi is reciprocal shape and v the row variance (live even if excluded).
  // In coordinates F and t = log(v/phi), the Jacobian to (log v, log phi)
  // is 1/F in either model. A symmetric gate flip can accompany either
  // the random walk or an independent angle on the square-root shares.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Negative binomial dispersion exchange
  //'
  //' @section Model and estimand of negative binomial dispersion exchange:
  //' For negative binomial rows with mean \eqn{\exp(\eta_i)} and variance
  //' \eqn{\mu_i+\phi\mu_i^2}, condition on all but the row variance `v`, its optional
  //' fair gate `open`, reciprocal shape `phi`, direct normal intercept `b` and
  //' independent standard normal row innovations. Integrate the row augmentation out. The
  //' amount stays positive at a closed gate.
  //'
  //' @section Derivation:
  //' 1. Hold \eqn{F=\phi+gv} fixed with \eqn{t=\log(v/\phi)}. The determinant from
  //'    \eqn{(\log v,\log\phi)} to \eqn{(\log F,t)} is \eqn{-1} at either gate. Given
  //'    `include` and `next_t`, set \eqn{\phi'=F/(1+g'e^{t'})} and \eqn{v'=\phi'e^{t'}}.
  //' 2. Flip a free gate symmetrically with probability 0.18. A closed-to-closed proposal
  //'    stays put. Each Gaussian walk in `t` is symmetric. For the independent move,
  //'    \eqn{\theta=\arctan(e^{t/2})} is uniform on the first quadrant. The induced
  //'    density is \eqn{q(t)=e^{t/2}/[\pi(1+e^t)]}. Add \eqn{\log q(t)-\log q(t')} only
  //'    for this branch. Each branch uses its own reverse move.
  //' 3. With \eqn{h=\sum_j v_j}, add the change in `log_parts()` plus
  //'    \eqn{\log(v'/v)-m\log(h'/h)} from `component_slice()`. Add the graph log prior
  //'    ratio of the reciprocal shape and \eqn{\log(\phi'/\phi)}. Translating the
  //'    intercept by `shift` \eqn{=(gv-g'v')/2} keeps the row-marginal mean fixed and has
  //'    unit derivative. Include its prior ratio.
  //' 4. For each row keep `residual` \eqn{a=T^{-1}(z)} and set \eqn{z'=T'(a)} where the
  //'    prime denotes the new map. Its Jacobian is the ratio of the new and old
  //'    derivatives at \eqn{a}. The joint map is triangular after the parameter move. Add
  //'    each log derivative ratio and \eqn{(z^2-z'^2)/2}.
  //' 5. Add the full likelihood difference from `ShapeStep::change()`. Reversing restores
  //'    the old gate, angle or walk, intercept and innovations, negating `change`.
  //'    Acceptance \eqn{\min(1,e^{\mathrm{change}})} therefore balances the two flows.
  //'
  //' @section What must not change:
  //' Keep the density of the actual graph coordinate, including its support. The row maps
  //' only propose. The two sources of dispersion need not have identical likelihoods.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `maths/checks/variance-components.py` and
  //' `tests/testthat/test-variance-components.R`.
  //' @noRd
  void dispersion(unsigned int chain, jags::RNG& rng, const reduced::Rows& rows, Position& now,
                  Vec& effects, Vec& eta, ShapeStep::Value& shape) const {
    const auto& parts = budget.components;
    const auto j = nested->order.front();
    const auto& term = rows.terms[j];
    const bool open = now.included[j];
    const bool include = !parts.gates.empty() && rng.uniform() < .18 ? !open : open;
    if (!open && !include) return;
    const double h = now.s.h[parts.unit], v = h*now.fractions[j], phi = shape.coordinate;
    const double total = phi + open*v, t = std::log(v/phi);
    const bool independent = rng.uniform() < .6;
    const double next_t = independent ? 2.*std::log(std::tan(1.5707963267948966*rng.uniform())) :
                                       t + (rng.uniform() < .65 ? .75 : 2.8)*rng.normal();
    const double ratio = std::exp(next_t), next_phi = total/(1. + include*ratio), next_v = next_phi*ratio;
    if (!(next_v > 0. && next_phi > 0. && std::isfinite(next_v + next_phi) && std::isfinite(1./next_phi))) return;
    const auto intercept = budget.normal_refs.columns.front().position;
    const double shift = .5*(open*v - include*next_v), b = now.lik.scaled.e[0];
    auto proposed = now.s;
    auto& next_h = proposed.h[parts.unit];
    next_h = 0.;
    const auto amount = [&](std::size_t a) { return a == j ? next_v : h*now.fractions[a]; };
    for (std::size_t a = 0; a < now.fractions.size(); ++a) next_h += amount(a);
    // Uniform partition and its Jacobian, shape prior on the log scale,
    // unit-Jacobian shift of the intercept, and (if used) angle proposal.
    double change = budget::log_parts(budget.prior, proposed) - budget::log_parts(budget.prior, now.s)
      + std::log(next_v/v) - now.fractions.size()*std::log(next_h/h)
      + log_density_at(budget.shape, chain, next_phi) - log_density_at(budget.shape, chain, phi)
      + std::log(next_phi/phi)
      + log_density_at(intercept, chain, b + shift) - log_density_at(intercept, chain, b);
    if (independent) change += .5*(t - next_t) + std::log1p(ratio) - std::log1p(v/phi);

    // Transport each row innovation at fixed standardized residual.
    // The local approximations define only this invertible map. The
    // acceptance step uses the full likelihood and derivative ratio.
    const double sd = open*std::sqrt(v), next_sd = include*std::sqrt(next_v);
    Vec moved(rows.n), innovations(rows.n);
    for (std::size_t i = 0; i < rows.n; ++i) {
      const auto a = term.first + reduced::idx(term.group, i);
      const double old = effects[a], base = eta[i] - sd*old;
      const reduced::RowTransport from(base, sd, phi, rows.y[i]);
      const reduced::RowTransport to(base + shift, next_sd, next_phi, rows.y[i]);
      const double residual = from.invert(old);
      const double value = to(residual);
      if (!std::isfinite(value)) return;
      innovations[i] = value;
      moved[i] = base + shift + next_sd*value;
      change += std::log(to.derivative(residual)/from.derivative(residual)) + .5*(old*old - value*value);
    }
    change += shape_step->change(rows, moved, shape.shape, 1./next_phi);
    if (!(std::log(rng.uniform()) < change)) return;
    for (std::size_t i = 0; i < rows.n; ++i) effects[term.first + reduced::idx(term.group, i)] = innovations[i];
    for (std::size_t a = 0; a < now.fractions.size(); ++a) now.fractions[a] = amount(a)/next_h;
    now.s.h[parts.unit] = next_h;
    now.included[j] = include;
    now.s.random_open[parts.unit] = std::any_of(now.included.begin(), now.included.end(), [](char g) { return g; });
    now.loading[j] = next_sd;
    now.lik.scaled.e[0] = b + shift;
    shape = {next_phi, 1./next_phi};
    eta.swap(moved);
  }

  // The total of the budget given the group effects: one factor scales all
  // parts, and with them the open coefficients and loadings. The likelihood
  // is that of the counts. The latent variables of large predictors would tie
  // the total to its current value, for example with separated data.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Common scale of the variance budget
  //'
  //' @section Model and estimand of common scale of the variance budget:
  //' Given group innovations, directions and gates, update the overall scale under the
  //' original row likelihood. In the single Bernoulli proposal the direct intercept also
  //' changes. Condition on ratios of the scaled quantities.
  //'
  //' @section Derivation:
  //' 1. Subtract `part`, the contribution of the scaled coefficients and loadings, from
  //'    `eta`. For log factor `at` equal to \eqn{u}, evaluate the original row likelihood
  //'    at \eqn{\eta_{\rm rest}+e^u\,\mathrm{part}}.
  //' 2. Multiplication of `f` and `h` by \eqn{e^{2u}} translates all log variances. Their
  //'    Jacobian is one. Use `log_parts()` at those amounts.
  //' 3. With `joint_beta`, the intercept changes from \eqn{b} to \eqn{e^u b}. Its prior
  //'    and the log Jacobian \eqn{u} enter the slice. The reverse translation uses
  //'    \eqn{-u} with reciprocal Jacobian. Slicing in the common log scale preserves the
  //'    conditional law.
  //'
  //' @section What must not change:
  //' Keep the offset outside the scaled predictor. Scale the intercept only when its
  //' prior and volume factor enter the slice.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `maths/checks/variance-components.py` and
  //' `tests/testthat/test-variance-components.R`.
  //' @noRd
  void stretch(unsigned int chain, jags::RNG& rng, const reduced::Rows& rows, const reduced::Shape& shape, Position& now,
               const Vec& effects, Vec& eta) {
    Vec own(rows.p, 0.), loading(now.loading.size(), 0.), part;
    for (std::size_t j = 0; j < budget.units.size(); ++j) {
      for (std::size_t c : budget.prior.units[j].columns) own[c] = now.lik.scaled.e[c];
      for (std::size_t c : budget.prior.units[j].random_columns) own[c] = now.lik.scaled.e[c];
      for (std::size_t c : budget.units[j].loadings) loading[c] = now.loading[c];
    }
    if (budget.joint_beta) own[0] = now.lik.scaled.e[0];
    reduced::linear_predictor(rows, own.data(), 1., loading.data(), effects.data(), part);
    bool any = false;
    for (std::size_t i = 0; i < rows.n; ++i) {
      part[i] -= rows.offset[i];
      eta[i] -= part[i];
      any = any || part[i] != 0.;
    }
    if (any) {
      budget::State moved = now.s;
      double& width = widths[chain].back();
      const double y = budget::slice([&](double at) {
        const double ratio = std::exp(2.*at);
        for (std::size_t j = 0; j < budget.units.size(); ++j) {
          moved.f[j] = ratio*now.s.f[j];
          moved.h[j] = ratio*now.s.h[j];
        }
        double answer = budget::log_parts(budget.prior, moved) + reduced::log_likelihood(rows, eta, part, std::exp(at), 1., shape);
        // Translation in all log variances. The extra intercept on its
        // original scale contributes the Jacobian exp(at).
        if (budget.joint_beta) answer += at + log_density_at(budget.normal_refs.columns.front().position, chain, std::exp(at)*own[0]);
        return std::isfinite(answer) ? answer : -budget::kInf;
      }, 0., width, rng);
      if (adapt && steps[chain] < 5000) width += (3.*std::abs(y) - width)/std::min(100, steps[chain] + 5);
      const double factor = std::exp(y);
      for (std::size_t j = 0; j < budget.units.size(); ++j) {
        now.s.f[j] *= factor*factor;
        now.s.h[j] *= factor*factor;
        for (double& d : now.s.delta[j]) d *= factor;
        for (std::size_t c : budget.prior.units[j].columns) now.lik.scaled.e[c] *= factor;
        for (std::size_t c : budget.prior.units[j].random_columns) now.lik.scaled.e[c] *= factor;
        for (std::size_t c : budget.units[j].loadings) now.loading[c] *= factor;
      }
      if (budget.joint_beta) now.lik.scaled.e[0] *= factor;
      for (double& x : part) x *= factor;
    }
    for (std::size_t i = 0; i < rows.n; ++i) eta[i] += part[i];
  }

  // Prior density of a coordinate at 'value'. All nodes but correlations keep
  // their values until the update ends, because the loadings are read from
  // the graph at new correlations.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Primitive prior score
  //'
  //' @section Model and estimand of primitive prior score:
  //' At fixed parents, a graph node has its declared prior density on its support.
  //' Evaluate that density at `value`.
  //'
  //' @section Derivation:
  //' 1. Reject values outside the open support, substitute the trial value, read its
  //'    prior log density and restore the node.
  //'
  //' @section What must not change:
  //' Deterministic descendants needed by the likelihood require separate evaluation.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  double log_density_at(int position, unsigned int chain, double value) const {
    jags::StochasticNode* node = group.entries[position].node;
    double lower, upper;
    node->support(&lower, &upper, 1, chain);
    if (!(value > lower && value < upper)) return -budget::kInf;
    const double before = *node->value(chain);
    node->setValue(&value, 1, chain);
    const double answer = node->logDensity(chain, jags::PDF_PRIOR);
    node->setValue(&before, 1, chain);
    return answer;
  }

  // Prior density of a coefficient without its factor
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Prior of a linked coefficient
  //'
  //' @section Model and estimand of prior of a linked coefficient:
  //' Let `at` be a direct or linked coefficient before its constant multiplier. Its
  //' primitive has the prior used by `log_density_at()`.
  //'
  //' @section Derivation:
  //' 1. Evaluate that prior at `own.inverse(at)` and add the log absolute derivative of
  //'    the inverse link from `own.log_slope`.
  //'
  //' @section What must not change:
  //' No slope adjustment is needed for an identity link.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  double coefficient_density(const CoefficientRef& own, unsigned int chain, double at) const {
    const double density = log_density_at(own.position, chain, own.inverse(at));
    return density > -budget::kInf ? density + own.log_slope(at) : density;
  }

  // Prior density of the logarithm 'at' of coordinate^power.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Log scale prior
  //'
  //' @section Model and estimand of log scale prior:
  //' A positive node \eqn{x} has a graph prior. The sampling coordinate is `at`
  //' \eqn{=p\log x} for nonzero `power` \eqn{p}.
  //'
  //' @section Derivation:
  //' 1. Invert with \eqn{x=e^{\mathrm{at}/p}}. The absolute derivative is \eqn{x/|p|}, so
  //'    add `at/power` to the log prior up to a constant.
  //'
  //' @section What must not change:
  //' A reciprocal scale has a negative power. Use its signed exponent in the inverse.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  double log_density(int position, double power, unsigned int chain, double at) const {
    const double value = std::exp(at/power);
    return value > 0. && std::isfinite(value) ? log_density_at(position, chain, value) + at/power : -budget::kInf;
  }

  // log(x^power) of an SD of random effects from its logarithm 'at' in
  // residual SDs
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Relative random effect scale
  //'
  //' @section Model and estimand of relative random effect scale:
  //' A relative SD is the product of a factor and the powered primitive, divided by
  //' residual `sd` for a physical prior.
  //'
  //' @section Derivation:
  //' 1. Subtract the log factor from `at`. Restore the log residual SD only for a raw
  //'    parameter.
  //'
  //' @section What must not change:
  //' The multiplier is applied once.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  static double own_log(const SpreadRef& own, double at, double sd) {
    return at - std::log(own.factor) + (own.raw ? std::log(sd) : 0.);
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Inactive log scale
  //'
  //' @section Model and estimand of inactive log scale:
  //' At a closed gate with unchanged likelihood, a separate scale has its conditional
  //' graph prior.
  //'
  //' @section Derivation:
  //' 1. Sample the node given its parents, return `power` times its log and restore the
  //'    original graph until the complete state is written.
  //'
  //' @section What must not change:
  //' Budget allocations have a different conditional prior.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  double prior_draw(int position, double power, unsigned int chain, jags::RNG& rng) const {
    jags::StochasticNode* node = group.entries[position].node;
    const double before = *node->value(chain);
    node->randomSample(&rng, chain);
    const double answer = power*std::log(*node->value(chain));
    node->setValue(&before, 1, chain);
    return answer;
  }

  // Gates, scales and values of all coefficients with normal priors
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Conditionally Gaussian coefficient block
  //'
  //' @section Model and estimand of conditionally Gaussian coefficient block:
  //' At given remaining coefficients, loadings and residual scale, update the normal
  //' block of `bt_gaussian_sampler()` under its gate and scale priors and the reduced
  //' Gaussian likelihood.
  //'
  //' @section Derivation:
  //' 1. `open_cells` and `open_table` synchronize the gate pattern. For redistribution
  //'    add the log density difference from `log_parts()` between active and inactive
  //'    assignments. For swaps use the two table cells with the other gates held fixed.
  //' 2. A private scale uses its transformed prior. A cell uses `budget::conditional()`
  //'    in its log SD or `refresh_half()` when inactive. For a common change \eqn{u}
  //'    multiply each associated variance by \eqn{e^{2u}} and score all parts
  //'    together.
  //' 3. `normal::Sweep::run()` integrates the active coefficients for its scale
  //'    and gate decisions, reversing marginal steps when requested, then restores
  //'    coefficients by a conditional Gaussian draw. Transfer the resulting flags and
  //'    scales back to `now`.
  //'
  //' @section What must not change:
  //' A shared multiplier changes every owned variance. Keep the table probabilities and
  //' the allocation change in the odds.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  void coefficients(unsigned int chain, jags::RNG& rng, Position& now, bool backward) {
    // The following callbacks implement the conditional priors in coefficients().
    struct Laws {
      const ReducedSampler& own;
      Position& now;
      unsigned int chain;
      jags::RNG& rng;
      const std::vector<BudgetUnitRefs>& parts;
      budget::Workspace work;

      void open_cells(const std::vector<char>& open) {
        for (std::size_t j = 0; j < parts.size(); ++j) {
          if (parts[j].term >= 0) now.s.open[j] = open[parts[j].term];
          if (parts[j].random_term >= 0) now.s.random_open[j] = open[parts[j].random_term];
        }
      }
      void open_table(const std::vector<char>& open) {
        const auto& units = own.budget.normal_refs.units;
        for (std::size_t i = 0; i < units.size(); ++i) if (units[i].table_bit >= 0) now.table_state[units[i].table_bit] = open[i];
      }
      // A gate changes the total that open parts of the budget divide, and the
      // amount of a unit with two halves.
      double divided(std::size_t j, const std::vector<char>& open) {
        if (!own.budget.prior.redistribute || std::none_of(parts.begin(), parts.end(), [j](const BudgetUnitRefs& part) {
          return part.term == static_cast<int>(j) || part.random_term == static_cast<int>(j);
        })) return 0.;
        std::vector<char> state = open;
        state[j] = 0;
        open_cells(state);
        const double off = budget::log_parts(own.budget.prior, now.s);
        state[j] = 1;
        open_cells(state);
        return budget::log_parts(own.budget.prior, now.s) - off;
      }
      double odds(std::size_t j, const std::vector<char>& open) {
        open_table(open);
        return own.log_odds(own.budget.normal_refs.units[j], now.table_state) + divided(j, open);
      }
      double exchange(std::size_t a, std::size_t b, const std::vector<char>& open) {
        std::vector<char> rest = open;
        rest[a] = rest[b] = 0;
        const int first = own.budget.normal_refs.units[a].table_bit, second = own.budget.normal_refs.units[b].table_bit;
        if (first < 0 || second < 0) return odds(b, rest) - odds(a, rest);
        open_table(rest);
        std::size_t index = 0;
        for (std::size_t t = 0; t < now.table_state.size(); ++t) if (now.table_state[t] != 0.) index += own.budget.stride[t];
        return std::log(own.budget.table[index + own.budget.stride[second]]) - std::log(own.budget.table[index + own.budget.stride[first]]) +
               divided(b, rest) - divided(a, rest);
      }
      std::function<double(double)> prior(std::size_t k, const std::vector<char>& open) {
        const NormalRefs::Scale& refs = own.budget.normal_refs.scales[k];
        if (refs.position >= 0) return [this, &refs](double at) { return own.log_density(refs.position, refs.power, chain, at); };
        open_cells(open);
        if (refs.common) {
          const double start = now.normal.log_scale[k];
          budget::State moved = now.s;
          return [this, start, moved](double at) mutable {
            const double ratio = std::exp(2.*(at - start));
            for (std::size_t j = 0; j < parts.size(); ++j) {
              if (parts[j].term >= 0) moved.f[j] = now.s.f[j]*ratio;
              if (parts[j].random_term >= 0) moved.h[j] = now.s.h[j]*ratio;
            }
            const double answer = budget::log_parts(own.budget.prior, moved);
            return std::isfinite(answer) ? answer : -budget::kInf;
          };
        }
        const budget::Radial part = budget::conditional(own.budget.prior, now.s, refs.unit, !refs.random,
                                                        refs.random ? now.s.random_open[refs.unit] : now.s.open[refs.unit]);
        const double shift = now.normal.log_scale.back();
        return [part, shift](double at) {
          const double f = std::exp(2.*(at + shift));
          return f > 0. && std::isfinite(f) ? part(at + shift) : -budget::kInf;
        };
      }
      double draw(std::size_t k, const std::vector<char>& open) {
        const NormalRefs::Scale& refs = own.budget.normal_refs.scales[k];
        if (refs.position >= 0) return own.prior_draw(refs.position, refs.power, chain, rng);
        if (refs.common) return now.normal.log_scale[k];
        open_cells(open);
        double& part = (refs.random ? now.s.h : now.s.f)[refs.unit];
        const double before = part;
        budget::refresh_half(own.budget.prior, now.s, refs.unit, !refs.random, rng, work);
        const double after = part;
        part = before;
        return now.normal.log_scale[k] + .5*std::log(after/before);
      }
      void moved(std::size_t k, double change) {
        const NormalRefs::Scale& refs = own.budget.normal_refs.scales[k];
        for (std::size_t j = 0; j < parts.size(); ++j) {
          const bool own_unit = static_cast<int>(j) == refs.unit;
          if ((own_unit && !refs.random) || (refs.common && parts[j].term >= 0)) now.s.f[j] *= std::exp(2.*change);
          if ((own_unit && refs.random) || (refs.common && parts[j].random_term >= 0)) now.s.h[j] *= std::exp(2.*change);
        }
      }
    } laws{*this, now, chain, rng, budget.units, {}};
    read_cells(now);
    normal::Sweep<Laws, jags::RNG>(budget.normal, now.normal, now.lik.scaled, now.sd, laws, rng).run(backward);
    laws.open_table(now.normal.open);
    laws.open_cells(now.normal.open);
    read_cells(now);
  }

  // A coefficient with any other prior
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Direct coefficient update
  //'
  //' @section Model and estimand of direct coefficient update:
  //' Given the other standardized coefficients, update coordinate \eqn{x} with \eqn{e_c=u
  //' x}, `unit` \eqn{u}, under its direct or linked prior and a reduced Gaussian
  //' likelihood.
  //'
  //' @section Derivation:
  //' 1. The residual linear term is `pull` \eqn{=g_c-\sum_{j\ne c}P_{cj}e_j}. Completing
  //'    the square gives mean \eqn{\mathrm{pull}/(uP_{cc})} and precision
  //'    \eqn{u^2P_{cc}}.
  //' 2. Add `coefficient_density()` to this quadratic. `budget::independent()` corrects
  //'    its Student proposal with the target and reverse density or takes a slice.
  //'
  //' @section What must not change:
  //' A numerical failure to resolve the curvature cannot be treated as zero information.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  void coefficient(unsigned int chain, jags::RNG& rng, const CoefficientRef& own, Likelihood& lik, double sd) {
    const std::size_t p = lik.h.size(), c = own.column;
    const double unit = own.factor*(own.raw ? 1./sd : 1.);
    double pull = lik.scaled.g[c];
    for (std::size_t j = 0; j < p; ++j) if (j != c) pull -= lik.scaled.P[c + p*j]*lik.scaled.e[j];
    const double curvature = lik.scaled.P[c + p*c]*unit*unit, mean = pull/lik.scaled.P[c + p*c]/unit;
    if (!(curvature > 0. && std::isfinite(mean))) throw std::runtime_error("Unresolved precision of a coefficient");
    const double value = budget::independent([&](double at) {
      return coefficient_density(own, chain, at) - .5*curvature*(at - mean)*(at - mean);
    }, lik.scaled.e[c]/unit, mean, curvature, rng);
    lik.scaled.e[c] = value*unit;
  }

  // Inverse of the powered log coordinate in log_density().
  double coordinate(double log_sd) const { return std::exp(log_sd/budget.sd_power); }

  // Prior density of the coefficients at the residual SD exp(at), which
  // leaves their physical values unchanged. 'moved' has the other parts of
  // the budget and receives the fixed ones.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Fixed physical coefficient prior
  //'
  //' @section Model and estimand of fixed physical coefficient prior:
  //' Change the residual SD to \eqn{s'} while fixing physical coefficients. Score their
  //' prior in the new standardized representation.
  //'
  //' @section Derivation:
  //' 1. Use `rescaled` for the normal block. A fixed directional variance must change by
  //'    \eqn{(s/s')^2}. Translation in its logarithm has unit Jacobian. Evaluate
  //'    `log_parts()` jointly.
  //' 2. For a separate prior in residual units evaluate the primitive at the new
  //'    standardized value and include \eqn{-\log s'} from changing the physical
  //'    coordinate back to that primitive.
  //'
  //' @section What must not change:
  //' Keep closed amounts in the prior. Coefficients already in physical units need no
  //' scale Jacobian.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  double coefficient_prior(unsigned int chain, const Position& now, const normal::Rescaled& rescaled, double at, budget::State& moved) const {
    const double log_ratio = std::log(now.sd) - at, ratio = std::exp(log_ratio);
    double answer = rescaled(log_ratio);
    if (answer == -budget::kInf) return answer;
    for (std::size_t j = 0; j < budget.units.size(); ++j) if (now.s.open[j] && budget.units[j].cell < 0) moved.f[j] = now.s.f[j]*ratio*ratio;
    if (!budget.units.empty()) answer += budget::log_parts(budget.prior, moved);
    for (const CoefficientRef& own : budget.direct) if (!own.raw) {
      answer += log_density_at(own.position, chain, now.lik.scaled.e[own.column]*ratio/own.factor) - at;
    }
    return answer;
  }

  // Set the residual SD and keep the physical values of the coefficients.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Physical coefficients across residual scales
  //'
  //' @section Model and estimand of physical coefficients across residual scales:
  //' For physical coefficients \eqn{\beta=s e}, translate the state from the old residual
  //' SD to the new `sd` at constant \eqn{\beta}.
  //'
  //' @section Derivation:
  //' 1. Scale `e` and active `delta` by the old to new SD ratio. Multiply the
  //'    corresponding directional variances by its square.
  //' 2. Restore normal innovations or centered coordinates according to the column
  //'    parametrization, then set the new SD.
  //'
  //' @section What must not change:
  //' Only open directional units have their lengths fixed by these physical coefficients.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  void keep_coefficients(Position& now, double sd) const {
    const double ratio = now.sd/sd;
    for (std::size_t j = 0; j < budget.units.size(); ++j) if (now.s.open[j] && budget.units[j].cell < 0) {
      now.s.f[j] *= ratio*ratio;
      for (double& d : now.s.delta[j]) d *= ratio;
    }
    for (double& e : now.lik.scaled.e) e *= ratio;
    for (std::size_t j = 0; j < budget.normal.units.size(); ++j) if (now.normal.open[j]) {
      for (std::size_t c : budget.normal.units[j].columns) {
        const normal::Column& column = budget.normal.columns[c];
        if (!column.raw) {
          now.normal.latent[c] = budget.normal_refs.innovation[c] ? now.normal.latent[c]*ratio :
                                                                    (now.lik.scaled.e[column.at] - column.mean)/column.base;
        }
      }
    }
    now.sd = sd;
  }

  // The correlation of a block of random effects and its SDs. With one
  // observation per effect, an exchangeable block with the SD t and the
  // correlation c has a likelihood that depends on them and on the residual
  // SD s only through s^2 + t^2 and t^2 c. Other structures are close to
  // this. A step along the curve with these two values
  // keeps all others of the data model. In coordinates (s^2 + t^2, t^2 c, z)
  // with the coordinate z of the correlation, the density of
  // (log s, log t, z) has the additional factor 1/s^2 along the curve. A
  // second step changes the correlation alone.
  struct Factor {
    const CorrelationRef& own;
    jags::StochasticNode* node;
    const std::vector<jags::DeterministicNode*>& path;
    const NodeRef& loading;
    unsigned int chain;
    double lower, upper;
    Vec graph, values;                  // the correlation factor

    Factor(const ReducedSampler& s, std::size_t at, unsigned int c)
        : own(s.budget.correlations[at]), node(s.group.entries[own.position].node), path(s.paths[at]), loading(s.budget.loading), chain(c),
          values(own.loadings.size()) {
      node->support(&lower, &upper, 1, chain);
    }
    // Rows of a covariance factor by its lower triangle, with their norms
    template<class Body>
    void each(Body&& f) const {
      for (std::size_t j = 0, c = 0; j < own.size; ++j) for (std::size_t i = j; i < own.size; ++i, ++c) f(i, own.loadings[c], c);
    }
    // MODEL AND ESTIMAND: ask the maintainer before changing them.
    // Record the decision in BayesToolsVerse (.agents/decisions/).
    //' Marginal relative standard deviations
    //'
    //' @section Model and estimand of marginal relative standard deviations:
    //' For loading factor \eqn{A}, independent standard innovations give relative
    //' covariance \eqn{AA^\top}.
    //'
    //' @section Derivation:
    //' 1. Sum the squares of the lower triangle entries in each row and take square roots.
    //'
    //' @section What must not change:
    //' Use the row index even though entries are stored by column.
    //'
    //' @section Decisions:
    //' None recorded
    //'
    //' @section Checks:
    //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
    //' @noRd
    Vec norms(const Vec& x) const {
      Vec out(own.size, 0.);
      each([&](std::size_t i, std::size_t c, std::size_t) { out[i] += x[c]*x[c]; });
      for (double& v : out) v = std::sqrt(v);
      return out;
    }
    // The factor of the graph at a value of the coordinate, and its prior
    // MODEL AND ESTIMAND: ask the maintainer before changing them.
    // Record the decision in BayesToolsVerse (.agents/decisions/).
    //' Correlation factor at a trial coordinate
    //'
    //' @section Model and estimand of correlation factor at a trial coordinate:
    //' At a candidate primitive correlation, recover unit row directions for the graph
    //' covariance conditional on all other primitives.
    //'
    //' @section Derivation:
    //' 1. Update deterministic descendants on the path from the node, read the loading
    //'    factor and divide each nonzero row by its norm. Return the prior density on the
    //'    original node in logs.
    //'
    //' @section What must not change:
    //' Keep zero rows zero. The graph provides the correlation transform.
    //'
    //' @section Decisions:
    //' None recorded
    //'
    //' @section Checks:
    //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
    //' @noRd
    double evaluate(double value) {
      if (!(value > lower && value < upper)) return -budget::kInf;
      node->setValue(&value, 1, chain);
      for (jags::DeterministicNode* child : path) child->deterministicSample(chain);
      loading.read(chain, graph);
      if (!std::all_of(graph.begin(), graph.end(), [](double v) { return std::isfinite(v); })) return -budget::kInf;
      const Vec norm = norms(graph);
      each([&](std::size_t i, std::size_t c, std::size_t j) { values[j] = norm[i] > 0. ? graph[c]/norm[i] : 0.; });
      return node->logDensity(chain, jags::PDF_PRIOR);
    }
    // MODEL AND ESTIMAND: ask the maintainer before changing them.
    // Record the decision in BayesToolsVerse (.agents/decisions/).
    //' Loading factor at specified marginal scales
    //'
    //' @section Model and estimand of loading factor at specified marginal scales:
    //' Given a normalized factor and the requested relative SDs, rebuild the corresponding
    //' covariance factor.
    //'
    //' @section Derivation:
    //' 1. Multiply each row of `values` by its own entry of `size`. This preserves the
    //'    inner products of normalized nonzero rows.
    //'
    //' @section What must not change:
    //' Restore every entry of a row together.
    //'
    //' @section Decisions:
    //' None recorded
    //'
    //' @section Checks:
    //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
    //' @noRd
    void scale(const Vec& size, Vec& x) const {
      each([&](std::size_t i, std::size_t c, std::size_t j) { x[c] = size[i]*values[j]; });
    }
    // Whether the last value left all effects uncorrelated, as with a closed
    // gate of the correlations
    bool diagonal() const {
      bool out = true;
      for (std::size_t j = 0, c = 0; j < own.size; ++j) for (std::size_t i = j; i < own.size; ++i, ++c) out = out && (i == j || values[c] == 0.);
      return out;
    }
  };

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Scalar correlation slice
  //'
  //' @section Model and estimand of scalar correlation slice:
  //' Given the remaining coordinates, `density` is the conditional log density in the
  //' graph correlation coordinate.
  //'
  //' @section Derivation:
  //' 1. Call `budget::slice()` with width no larger than the support span. During
  //'    adaptation update the width from three times the absolute move.
  //'
  //' @section What must not change:
  //' Use one fixed width for the entire slice.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  template<class Density>
  double correlation_slice(unsigned int chain, jags::RNG& rng, const Factor& factor, Density&& density, double z, double& width) const {
    const double next = budget::slice(density, z, std::min(width, factor.upper - factor.lower), rng);
    if (adapt && steps[chain] < 5000) width += (3.*std::abs(next - z) - width)/std::min(100, steps[chain] + 5);
    return next;
  }

  // The correlation alone
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Correlation at fixed marginal scales
  //'
  //' @section Model and estimand of correlation at fixed marginal scales:
  //' Hold relative SDs and the other covariance coordinates fixed. Target the primitive
  //' correlation prior times the likelihood supplied in `Loaded`.
  //'
  //' @section Derivation:
  //' 1. Zero marginal scales remove the whole term, so draw from the prior. For a
  //'    diagonal factor a prior proposal retained only if still diagonal is reversible
  //'    within the equal-likelihood set.
  //' 2. Slice the primitive using `Factor::evaluate()` and `Factor::scale()` at the
  //'    original row norms. Commit the accepted factor and refresh the likelihood.
  //'
  //' @section What must not change:
  //' Follow the diagonal proposal by the ordinary slice from every state with active
  //' scales.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  void correlation_step(unsigned int chain, jags::RNG& rng, Position& now, std::size_t at, const Loaded& likelihood) {
    Factor factor(*this, at, chain);
    double& z = now.correlation[at];
    const Vec size = factor.norms(now.loading);
    if (std::all_of(size.begin(), size.end(), [](double v) { return v == 0.; })) {
      // Without random effects the correlation follows its prior.
      factor.node->randomSample(&rng, chain);
      z = *factor.node->value(chain);
      factor.evaluate(z);
      return;
    }
    factor.evaluate(z);
    if (factor.diagonal()) {
      // The likelihood is the same for all values without a correlation. Move
      // among these first. The step below has to follow from every value.
      factor.node->randomSample(&rng, chain);
      const double value = *factor.node->value(chain);
      factor.evaluate(value);
      if (factor.diagonal()) z = value;
    }
    Vec trial = now.loading;
    const std::size_t each = budget.units.size() + budget.spreads.size() + 2*budget.correlations.size();
    z = correlation_slice(chain, rng, factor, [&](double value) {
      const double prior = factor.evaluate(value);
      if (prior == -budget::kInf) return prior;
      factor.scale(size, trial);
      const double answer = prior + likelihood.value(trial);
      return std::isnan(answer) ? -budget::kInf : answer;
    }, z, widths[chain][likelihood.form*each + budget.units.size() + budget.spreads.size() + 2*at + 1]);
    factor.evaluate(z);
    factor.scale(size, now.loading);
    likelihood.moved();
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Integrated correlation update
  //'
  //' @section Model and estimand of integrated correlation update:
  //' Given the remaining regression parameters, a free correlation affects the Gaussian
  //' density integrated over group innovations.
  //'
  //' @section Derivation:
  //' 1. When a residual SD is available outside separate predictors, first take the
  //'    `correlation_with_sd()` step. Then take `correlation_step()` at fixed marginal
  //'    scales. Each preserves the conditional posterior.
  //'
  //' @section What must not change:
  //' The curve step alone need not connect all correlation values.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  void correlation(unsigned int chain, jags::RNG& rng, const reduced::Plan& plan, Position& now, std::size_t at) {
    if (budget.sd >= 0 && !budget.predictor) correlation_with_sd(chain, rng, plan, now, at);
    correlation_step(chain, rng, now, at, integrated(plan, now, false));
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Joint correlation and SD curve
  //'
  //' @section Model and estimand of joint correlation and SD curve:
  //' Given physical coefficients, preserve the posterior along a curve of constant
  //' \eqn{s^2+t^2} and \eqn{t^2 c(z)}, where \eqn{s} is residual SD, \eqn{t^2} is mean
  //' marginal variance of this term and \eqn{c(z)} the correlation of its first two
  //' effects. Hold ratios of its marginal scales fixed.
  //'
  //' @section Derivation:
  //' 1. At a trial coordinate set `gain` \eqn{=c(z)/c(z')} and `variance`
  //'    \eqn{=1+(t^2/s^2)(1-\mathrm{gain})}. Require both positive. Multiply member
  //'    loadings by the square root of gain divided by variance and other covered
  //'    loadings by the inverse square root of variance.
  //' 2. The absolute determinant from \eqn{(\log s,\log t,z)} to the two invariants and
  //'    \eqn{z} is \eqn{4s^2t^2|c(z)|}. Only \eqn{s^2} varies on the curve, so subtract
  //'    twice `log_sd`.
  //' 3. Include the primitive correlation prior, transformed SD priors,
  //'    `coefficient_prior()` and the full reduced likelihood at each trial. Slice and
  //'    restore the accepted physical coefficients.
  //'
  //' @section What must not change:
  //' Only special designs have constant likelihood along this curve. Keep the likelihood
  //' even for nonunit weights.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  void correlation_with_sd(unsigned int chain, jags::RNG& rng, const reduced::Plan& plan, Position& now, std::size_t at) {
    const CorrelationRef& own = budget.correlations[at];
    const std::size_t K = own.size, k = budget.units.size(), count = budget.spreads.size();
    double& z = now.correlation[at];
    Factor factor(*this, at, chain);
    const Vec size = factor.norms(now.loading);
    double relative = 0.;               // t^2 in units of the current s^2
    for (double v : size) relative += v*v/static_cast<double>(K);
    Likelihood& lik = now.lik;
    const std::size_t p = plan.p;
    Vec beta(p), state(plan.output()), trial;
    for (std::size_t c = 0; c < p; ++c) beta[c] = lik.scaled.e[c]*now.sd;
    const std::size_t first = k + count + 2*at;
    if (std::all_of(size.begin(), size.end(), [](double v) { return v > 0.; })) {
      if (factor.evaluate(z) == -budget::kInf) throw std::runtime_error("Invalid correlation of random effects");
      const double start = factor.values[1];   // correlation of the first two effects
      if (start == 0.) return;
      std::vector<char> scaled(now.loading.size(), 0);
      for (const BudgetUnitRefs& unit : budget.units) for (std::size_t c : unit.loadings) scaled[c] = 1;
      for (const SpreadRef& spread : budget.spreads) for (std::size_t c : spread.loadings) scaled[c] = 1;
      std::vector<char> member(now.loading.size(), 0);
      if (own.unit >= 0) for (std::size_t c : budget.units[own.unit].loadings) member[c] = 1;
      for (std::size_t c : own.loadings) member[c] = 1;
      const normal::Rescaled rescaled(budget.normal, now.normal, lik.scaled);
      budget::State moved = now.s;
      Vec spread;
      double variance = 1., gain = 1.;  // s^2 and t^2 relative to their current values
      const auto density = [&](double value) {
        const double prior = factor.evaluate(value);
        if (prior == -budget::kInf) return prior;
        gain = value == z ? 1. : start/factor.values[1];
        variance = 1. + relative*(1. - gain);
        if (!(gain > 0. && variance > 0. && std::isfinite(gain))) return -budget::kInf;
        const double log_sd = std::log(now.sd) + .5*std::log(variance), other = 1./std::sqrt(variance), inner = std::sqrt(gain/variance);
        double answer = prior - 2.*log_sd + log_density(budget.sd, budget.sd_power, chain, log_sd);
        if (answer == -budget::kInf) return answer;
        for (std::size_t j = 0; j < k; ++j) if (now.s.random_open[j] && budget.units[j].random_cell < 0) {
          moved.h[j] = now.s.h[j]*(static_cast<int>(j) == own.unit ? gain : 1.)/variance;
        }
        answer += coefficient_prior(chain, now, rescaled, log_sd, moved);
        spread = now.spread;
        for (std::size_t j = 0; j < count; ++j) {
          const SpreadRef& law = budget.spreads[j];
          if (now.spread_open[j]) {
            const bool inside = std::find(own.spreads.begin(), own.spreads.end(), j) != own.spreads.end();
            spread[j] += std::log(inside ? inner : other);
            answer += log_density(law.position, law.power, chain, own_log(law, spread[j], std::exp(log_sd)));
          } else if (law.raw) {
            spread[j] -= .5*std::log(variance);
          }
        }
        if (answer == -budget::kInf) return answer;
        trial = now.loading;
        for (std::size_t c = 0; c < trial.size(); ++c) if (scaled[c]) trial[c] *= member[c] ? inner : other;
        factor.each([&](std::size_t i, std::size_t c, std::size_t j) { trial[c] = size[i]*inner*factor.values[j]; });
        reduced::reduce(plan, trial.data(), state.data());
        answer += reduced::log_density(plan, beta.data(), std::exp(log_sd), state.data());
        return std::isnan(answer) ? -budget::kInf : answer;
      };
      const double next = correlation_slice(chain, rng, factor, density, z, widths[chain][first]);
      if (next != z) {
        density(next);
        z = next;
        now.loading = trial;
        now.spread = spread;
        now.s.h = moved.h;
        keep_coefficients(now, now.sd*std::sqrt(variance));
      }
    }
  }

  // The likelihood of the loadings with the group effects integrated out
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Integrated loading likelihood
  //'
  //' @section Model and estimand of integrated loading likelihood:
  //' With physical coefficients and residual SD fixed, score the Gaussian likelihood at
  //' changed relative loadings after integrating the standard normal group innovations.
  //'
  //' @section Derivation:
  //' 1. Reduce the plan at the trial factor and evaluate `reduced::log_density()` with
  //'    the same physical coefficients.
  //' 2. For a bounded scale trial, `resolved()` compares the remaining diagonal
  //'    precisions with their original values. Reject an unresolved changed factor by
  //'    returning minus infinity. Keep the starting value evaluable.
  //' 3. After acceptance, rebuild the quadratic and its standardized score.
  //'
  //' @section What must not change:
  //' This is a numerical rejection. It does not repair a covariance or define a new
  //' prior, and the start exemption limits the balance argument at unresolved states.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  Loaded integrated(const reduced::Plan& plan, Position& now, bool bounded) const {
    Vec beta(plan.p);
    for (std::size_t c = 0; c < plan.p; ++c) beta[c] = now.lik.scaled.e[c]*now.sd;
    return {0, [&plan, sd = now.sd, beta, bounded, start = now.loading, state = Vec(plan.output())](const Vec& loading) mutable {
      reduced::reduce(plan, loading.data(), state.data());
      // From a start with a very low likelihood the slice has no upper end.
      if (bounded && loading != start && !reduced::resolved(plan, state.data())) return -budget::kInf;
      return reduced::log_density(plan, beta.data(), sd, state.data());
    }, [&plan, &now] {
      Vec state(plan.output());
      reduced::reduce(plan, now.loading.data(), state.data());
      bind(plan, state, now.lik);
      rescale(now.lik, now.sd);
    }};
  }

  // The residual SD, once with the standardized and once with the physical
  // values held fixed of the coefficients whose priors are in its units.
  // The SDs of random effects keep their ratio to it.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Residual scale conditionals
  //'
  //' @section Model and estimand of residual scale conditionals:
  //' Given relative loadings, update \eqn{t=\log s} under the transformed scale priors
  //' and integrated Gaussian likelihood. Use both fixed standardized and fixed physical
  //' coefficient conditionings.
  //'
  //' @section Derivation:
  //' 1. Write physical coefficients as \eqn{s e_B+b}. Expand their quadratic into `same`
  //'    times \eqn{s^2}, `cross` times \eqn{s} and `other`. At fixed \eqn{e_B,b}, the
  //'    variable log likelihood is \eqn{-nt-(\mathrm{cross}/s+\mathrm{other}/s^2)/2}.
  //' 2. Differentiation gives \eqn{\mathrm{other}\,u^2+\mathrm{cross}\,u/2=n} at
  //'    \eqn{u=1/s} with curvature \eqn{n+\mathrm{other}\,u^2}. Use these to initialize
  //'    `budget::independent()` or use `budget::slice()` for irregular cases.
  //' 3. At fixed physical coefficients use their current `fit` in
  //'    \eqn{-nt-\mathrm{fit}/(2s^2)}. The likelihood mode is
  //'    \eqn{\log(\mathrm{fit}/n)/2} with curvature \eqn{2n}. Include
  //'    `coefficient_prior()` in this conditional and restore standardized coordinates.
  //'
  //' @section What must not change:
  //' Both steps require the residual prior and the changing physical SD priors. Keep
  //' inactive physical scales unchanged.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  void scale(unsigned int chain, jags::RNG& rng, Position& now, const std::vector<char>& owned, double n) {
    budget::State& s = now.s;
    Likelihood& lik = now.lik;
    double& sd = now.sd;
    const std::size_t p = owned.size();
    const auto log_prior = [&](double at) {
      double answer = log_density(budget.sd, budget.sd_power, chain, at);
      for (std::size_t j = 0; j < budget.spreads.size(); ++j) if (budget.spreads[j].raw && now.spread_open[j]) {
        const SpreadRef& own = budget.spreads[j];
        answer += log_density(own.position, own.power, chain, now.spread[j] - std::log(own.factor) + at);
      }
      return answer;
    };
    const double start = std::log(sd);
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
    const normal::Rescaled rescaled(budget.normal, now.normal, lik.scaled);
    const auto physical = [&](double at) {
      const double value = std::exp(at);
      return log_prior(at) - n*at - .5*fit/(value*value) + coefficient_prior(chain, now, rescaled, at, moved);
    };
    t = regular && fit > 0. ? budget::independent(physical, std::log(sd), .5*std::log(fit/m), 2.*m, rng) :
                              budget::slice(physical, std::log(sd), width, rng);
    keep_coefficients(now, std::exp(t));
    for (std::size_t j = 0; j < budget.spreads.size(); ++j) {
      if (budget.spreads[j].raw && !now.spread_open[j]) now.spread[j] += start - std::log(sd);
    }
    rescale(lik, sd);
  }

  // The variance of each random half in the likelihood. It scales rows of
  // the covariance factors, so a step costs one factorization.
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Integrated random scale update
  //'
  //' @section Model and estimand of integrated random scale update:
  //' Given coefficients, gates and correlations, the posterior of each active random
  //' variance uses the likelihood marginalized over the group effects.
  //'
  //' @section Derivation:
  //' 1. Pass `integrated()` with its scale trial resolution check to `random_steps()` in
  //'    the requested sweep order.
  //'
  //' @section What must not change:
  //' Defer the refresh of the quadratic until the last scale change.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  void random_parts(unsigned int chain, jags::RNG& rng, const reduced::Plan& plan, Position& now, bool backward) {
    random_steps(chain, rng, now, backward, integrated(plan, now, true));
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Random variance slices
  //'
  //' @section Model and estimand of random variance slices:
  //' At fixed gates, coefficients and correlation directions, update log SDs of random
  //' halves and separately declared scales under the supplied likelihood or effect
  //' density.
  //'
  //' @section Derivation:
  //' 1. For log SD `y`, a trial `at` multiplies the assigned loading rows by
  //'    \eqn{\exp(\mathrm{at}-y)}. Slice against the likelihood times the appropriate
  //'    `budget::conditional()` or transformed primitive prior.
  //' 2. Skip amounts owned by the active component update and normal cells. Draw unused
  //'    separate scales from their prior. The reversed sweep visits the same coordinates
  //'    in the opposite order.
  //' 3. At fixed effects or innovations commit each change immediately. For integrated
  //'    effects rebuild the quadratic once at the end.
  //'
  //' @section What must not change:
  //' Do not multiply an entire covariance factor when the SD owns just one row.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' `tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
  //' @noRd
  void random_steps(unsigned int chain, jags::RNG& rng, Position& now, bool backward, const Loaded& likelihood) {
    const std::size_t k = budget.units.size(), count = k + budget.spreads.size();
    const std::size_t first = likelihood.form*(count + 2*budget.correlations.size());
    budget::State& s = now.s;
    Vec& loading = now.loading;
    const double sd = now.sd;
    Vec trial;
    bool moved = false;
    // Slice update of a log SD 'y' that scales the given loadings
    const auto update = [&](std::size_t j, double y, const std::vector<std::size_t>& scaled, const auto& prior) {
      const auto rescaled = [&](double at) {
        trial = loading;
        for (std::size_t c : scaled) trial[c] *= std::exp(at - y);
      };
      double& width = widths[chain][first + j];
      const double next = budget::slice([&](double at) {
        const double value = std::exp(2.*at);
        if (!(value > 0. && std::isfinite(value))) return -budget::kInf;
        rescaled(at);
        const double answer = prior(at) + likelihood.value(trial);
        return std::isnan(answer) ? -budget::kInf : answer;
      }, y, width, rng);
      if (adapt && steps[chain] < 5000) width += (3.*std::abs(next - y) - width)/std::min(100, steps[chain] + 5);
      rescaled(next);
      loading = trial;
      // The effects of the other forms change at once.
      if (likelihood.form) likelihood.moved();
      moved = true;
      return next;
    };
    for (std::size_t i = 0; i < count; ++i) {
      const std::size_t j = backward ? count - 1 - i : i;
      if (j < k) {
        if ((static_cast<int>(j) == budget.components.unit && update_components()) || !budget.prior.units[j].random ||
            !s.random_open[j] || budget.units[j].random_cell >= 0) continue;
        const budget::Radial prior = budget::conditional(budget.prior, s, j, false, true);
        s.h[j] = std::exp(2.*update(j, .5*std::log(s.h[j]), budget.units[j].loadings, prior));
        continue;
      }
      const SpreadRef& own = budget.spreads[j-k];
      double& y = now.spread[j-k];
      if (now.spread_open[j-k]) {
        y = update(j, y, own.loadings, [&](double at) { return log_density(own.position, own.power, chain, own_log(own, at, sd)); });
      } else {
        // Without random effects the SD follows its prior.
        y = prior_draw(own.position, own.power, chain, rng) - own_log(own, 0., sd);
      }
    }
    if (moved && !likelihood.form) likelihood.moved();
  }
};

}  // namespace

jags::Sampler* make_reduced_sampler(jags::GraphView* view, ResolvedGroup group, const jags::Graph& graph,
                                   const std::shared_ptr<std::vector<RecordPtr>>& collector) {
  if (!group.reduced) throw std::runtime_error("Missing plan of the joint sampler");
  return new ReducedSampler(view, std::move(group), graph, collector);
}

}  // namespace bt
