// The BayesTools JAGS module: Gaussian mixed models in reduced form.
//   state <- btreduce(loadings[], plan[], size)
//   zero   ~ dbtreduced(beta[], sd, state[], plan[])
// JAGS keeps 'state' until a loading changes, so that a move of the
// coefficients or of the residual SD costs one quadratic form. The group
// effects are drawn afterwards from their exact conditional law.
//
// Binomial data with a logit link are Gaussian given Polya-Gamma weights:
//   weight ~ dbtweights(trials[])
//   plan  <- btweigh(weight[], rows[])
//   effect ~ dbteffects(beta[], loadings[], plan[], index[])
// The weights have a sampler of their own. The group effects have no
// observed descendant, so that JAGS draws them after each iteration.
//
//   z ~ dbtbetalogit(a, b)
// is the logit of a Beta(a, b) variable. Its density is log-concave for any
// shapes, and no value rounds to zero or one.
#define R_NO_REMAP
#include "r_native_rng.h"
#include "binomial_reduced.h"
#include "normal_sweep.h"

#include <distribution/ScalarDist.h>
#include <distribution/VectorDist.h>
#include <function/VectorFunction.h>
#include <graph/StochasticNode.h>
#include <module/Module.h>
#include <rng/RNG.h>
#include <sampler/GraphView.h>
#include <sampler/Sampler.h>
#include <sampler/SamplerFactory.h>
#include <util/nainf.h>

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Random.h>

#include <algorithm>
#include <cstdio>
#include <list>
#include <memory>
#include <string>

namespace {

using Args = std::vector<const double*>;
using Lengths = std::vector<unsigned long>;
using bt::reduced::Plan;

bool finite(const double* x, unsigned long n) {
  return std::all_of(x, x + n, [](double v) { return std::isfinite(v); });
}

class Reduce final : public jags::VectorFunction {
public:
  Reduce() : VectorFunction("btreduce", 3) {}
  bool checkParameterFixed(std::vector<bool> const& mask) const override { return mask[2]; }
  bool checkParameterLength(const Lengths& len) const override {
    return len[0] > 0 && len[1] >= bt::reduced::kHeader && len[2] == 1;
  }
  unsigned long length(const Lengths&, const Args& arg) const override {
    return Plan::at(arg[2], 0);
  }
  void evaluate(double* value, const Args& arg, const Lengths& len) const override {
    const Plan plan(arg[1], len[1]);
    if (len[0] < plan.loads || arg[2][0] != static_cast<double>(plan.output()))
      throw std::domain_error("Missing covariance loadings.");
    bt::reduced::reduce(plan, arg[0], value);
  }
};

// Coefficients with a given precision among the open ones, those whose
// coordinate is not zero, from independent standard normal coordinates
class Gram final : public jags::VectorFunction {
public:
  Gram() : VectorFunction("btgram", 2) {}
  bool checkParameterFixed(std::vector<bool> const& mask) const override { return mask[1]; }
  bool checkParameterLength(const Lengths& len) const override { return len[0] > 0 && len[1] == len[0]*len[0]; }
  unsigned long length(const Lengths& len, const Args&) const override { return len[0]; }
  void evaluate(double* value, const Args& arg, const Lengths& len) const override {
    bt::normal::whiten(arg[1], len[0], arg[0], value);
  }
};

class Reduced final : public jags::VectorDist {
public:
  Reduced() : VectorDist("dbtreduced", 4) {}
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  bool checkParameterLength(const Lengths& len) const override {
    return len[0] > 0 && len[1] == 1 && len[2] > 1 && len[3] >= bt::reduced::kHeader;
  }
  bool checkParameterValue(const Args& par, const Lengths& len) const override {
    return finite(par[0], len[0]) && par[1][0] > 0.0 && std::isfinite(par[1][0]) && finite(par[2], len[2]);
  }
  unsigned long length(const Lengths&) const override { return 1; }
  double logDensity(const double*, jags::PDFType, const Args& par, const Lengths& len) const override {
    const Plan plan(par[3], len[3]);
    if (plan.p != len[0] || plan.output() != len[2]) throw std::domain_error("Inconsistent Gaussian reduction.");
    return bt::reduced::log_density(plan, par[0], par[1][0], par[2]);
  }
  void randomSample(double*, const Args&, const Lengths&, jags::RNG*) const override {
    throw std::logic_error("dbtreduced requires the observed statistics");
  }
  void support(double* lower, double* upper, const Args&, const Lengths&) const override {
    lower[0] = JAGS_NEGINF;
    upper[0] = JAGS_POSINF;
  }
};

using bt::reduced::Rows;

class Weigh final : public jags::VectorFunction {
public:
  Weigh() : VectorFunction("btweigh", 2) {}
  bool checkParameterFixed(std::vector<bool> const& mask) const override { return mask[1]; }
  bool checkParameterLength(const Lengths& len) const override { return len[0] > 0 && len[1] >= bt::reduced::kRows; }
  unsigned long length(const Lengths& len, const Args& arg) const override { return Rows::plan_length(arg[1], len[1]); }
  void evaluate(double* value, const Args& arg, const Lengths& len) const override {
    const Rows rows(arg[1], len[1]);
    if (rows.n != len[0]) throw std::domain_error("Supply one weight per row.");
    bt::reduced::weigh(rows, rows.k, arg[0], value);
  }
};

// Weights PG(trials, 0). Their density is constant with respect to this law.
class Weights final : public jags::VectorDist {
public:
  Weights() : VectorDist("dbtweights", 1) {}
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  bool checkParameterLength(const Lengths& len) const override { return len[0] > 0; }
  bool checkParameterValue(const Args& par, const Lengths& len) const override {
    return std::all_of(par[0], par[0] + len[0], [](double b) { return b >= 1. && b == std::floor(b) && b < 1e9; });
  }
  unsigned long length(const Lengths& len) const override { return len[0]; }
  double logDensity(const double* x, jags::PDFType, const Args&, const Lengths& len) const override {
    return std::all_of(x, x + len[0], [](double w) { return w > 0. && std::isfinite(w); }) ? 0. : JAGS_NEGINF;
  }
  void randomSample(double* x, const Args& par, const Lengths& len, jags::RNG* rng) const override {
    const std::vector<double> eta(len[0], 0.);
    bt::reduced::WeightLaw(par[0], len[0]).draw(par[0], eta.data(), x, *rng);
  }
  void support(double* lower, double* upper, const Args&, const Lengths& len) const override {
    std::fill(lower, lower + len[0], 0.);
    std::fill(upper, upper + len[0], JAGS_POSINF);
  }
};

// The group effects given everything else. They enter no other density.
class Effects final : public jags::VectorDist {
public:
  Effects() : VectorDist("dbteffects", 4) {}
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  bool checkParameterLength(const Lengths& len) const override {
    return len[0] > 0 && len[1] > 0 && len[2] >= bt::reduced::kHeader && len[3] > 0;
  }
  bool checkParameterValue(const Args& par, const Lengths& len) const override {
    return finite(par[0], len[0]) && finite(par[1], len[1]);
  }
  unsigned long length(const Lengths& len) const override { return len[3]; }
  double logDensity(const double*, jags::PDFType, const Args&, const Lengths&) const override { return 0.; }
  void randomSample(double* x, const Args& par, const Lengths& len, jags::RNG* rng) const override {
    const Plan plan(par[2], len[2]);
    if (plan.p != len[0] || plan.loads > len[1] || plan.K != len[3]) throw std::domain_error("Inconsistent group effects.");
    bt::reduced::draw_effects(plan, par[0], 1., par[1], [rng] { return rng->normal(); }, x);
  }
  void support(double* lower, double* upper, const Args&, const Lengths& len) const override {
    std::fill(lower, lower + len[3], JAGS_NEGINF);
    std::fill(upper, upper + len[3], JAGS_POSINF);
  }
};

// Draws the group effects given the weights and then the weights given the
// linear predictor. The effects are not a part of the state, so that all
// other samplers use the likelihood with integrated effects.
class WeightSampler final : public jags::Sampler {
  jags::GraphView* view_;
  const jags::Node *beta_, *loading_, *plan_, *rows_;
  bt::reduced::WeightLaw law_;

public:
  WeightSampler(jags::GraphView* view, const jags::StochasticNode* zero)
      : Sampler(view), view_(view), beta_(zero->parents()[0]), loading_(zero->parents()[2]->parents()[0]),
        plan_(zero->parents()[3]), rows_(plan_->parents()[1]),
        law_(Rows(rows_->value(0), rows_->length()).trials, Rows(rows_->value(0), rows_->length()).n) {}
  std::string name() const override { return "BayesTools::LogitWeights"; }
  bool isAdaptive() const override { return false; }
  void adaptOff() override {}
  bool checkAdaptation() const override { return true; }
  void update(unsigned int chain, jags::RNG* rng) override {
    const Rows rows(rows_->value(chain), rows_->length());
    std::vector<double> effects(rows.K), eta, weight(rows.n);
    if (rows.K) {
      const Plan plan(plan_->value(chain), plan_->length());
      bt::reduced::draw_effects(plan, beta_->value(chain), 1., loading_->value(chain), [rng] { return rng->normal(); }, effects.data());
    }
    bt::reduced::linear_predictor(rows, beta_->value(chain), loading_->value(chain), effects.data(), eta);
    law_.draw(rows.trials, eta.data(), weight.data(), *rng);
    view_->setValue(weight, chain);
  }
};

class WeightFactory final : public jags::SamplerFactory {
public:
  std::string name() const override { return "BayesTools::LogitWeights"; }
  std::vector<jags::Sampler*> makeSamplers(std::list<jags::StochasticNode*> const& nodes, jags::Graph const& graph) const override {
    std::vector<jags::Sampler*> out;
    for (jags::StochasticNode* node : nodes) if (node->distribution()->name() == "dbtweights") {
      auto* view = new jags::GraphView(std::vector<jags::StochasticNode*>{node}, graph);
      const jags::StochasticNode* zero = nullptr;
      for (const jags::StochasticNode* child : view->stochasticChildren()) {
        if (child->distribution()->name() == "dbtreduced") zero = child;
      }
      if (zero) out.push_back(new WeightSampler(view, zero));
      else delete view;
    }
    return out;
  }
};

class BetaLogit final : public jags::ScalarDist {
public:
  BetaLogit() : ScalarDist("dbtbetalogit", 2, jags::DIST_UNBOUNDED) {}
  bool checkParameterValue(Args const& par) const override {
    return par[0][0] > 0. && par[1][0] > 0. && std::isfinite(par[0][0]) && std::isfinite(par[1][0]);
  }
  double logDensity(double z, jags::PDFType, Args const& par, const double*, const double*) const override {
    if (!std::isfinite(z)) return JAGS_NEGINF;
    const double a = par[0][0], b = par[1][0];
    const double kernel = z > 0. ? -b*z - (a + b)*std::log1p(std::exp(-z)) : a*z - (a + b)*std::log1p(std::exp(z));
    return kernel + std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b);
  }
  double randomSample(Args const& par, const double*, const double*, jags::RNG* rng) const override {
    const double x = bt::budget::log_gamma_draw(par[0][0], *rng);
    return x - bt::budget::log_gamma_draw(par[1][0], *rng);
  }
};

class BayesToolsModule final : public jags::Module {
public:
  BayesToolsModule() : jags::Module("BayesTools") {
    insert(new Reduce);
    insert(new Reduced);
    insert(new Gram);
    insert(new Weigh);
    insert(new Weights);
    insert(new Effects);
    insert(new BetaLogit);
    insert(new WeightFactory);
  }
  ~BayesToolsModule() override {
    unload();
    for (auto* f : functions()) delete f;
    for (auto* d : distributions()) delete d;
    for (auto* s : samplerFactories()) delete s;
  }
};
BayesToolsModule bt_jags_module;

template <class Body>
SEXP guarded(Body&& body) {
  char message[512];
  try {
    return body();
  } catch (const std::exception& e) {
    std::snprintf(message, sizeof(message), "%s", e.what());
  } catch (...) {
    std::snprintf(message, sizeof(message), "The Gaussian reduction failed.");
  }
  Rf_error("%s", message);
}

std::vector<bt::reduced::Term> read_terms(SEXP Zs, SEXP groups, std::size_t n) {
  std::vector<bt::reduced::Term> terms;
  for (int b = 0; b < Rf_length(Zs); ++b) {
    SEXP Z = VECTOR_ELT(Zs, b), g = VECTOR_ELT(groups, b);
    if (!Rf_isMatrix(Z) || TYPEOF(Z) != REALSXP || TYPEOF(g) != INTSXP ||
        static_cast<std::size_t>(Rf_nrows(Z)) != n || static_cast<std::size_t>(Rf_length(g)) != n)
      throw std::domain_error("Every random term needs one design row and group per observation.");
    const int count = *std::max_element(INTEGER(g), INTEGER(g) + n);
    terms.push_back({REAL(Z), INTEGER(g), static_cast<std::size_t>(Rf_ncols(Z)), static_cast<std::size_t>(count)});
  }
  return terms;
}

}  // namespace

// Zs: weighted designs, groups: integer rows, sizes: groups per term. 'tail'
// holds the whitened residual and the orthonormal basis of the predictors.
extern "C" SEXP bt_gaussian_plan(SEXP R_x, SEXP qy, SEXP rss, SEXP log_weight, SEXP tail, SEXP Zs, SEXP groups,
                                 SEXP limit) {
  if (!Rf_isMatrix(R_x) || !Rf_isMatrix(tail) || TYPEOF(Zs) != VECSXP || TYPEOF(groups) != VECSXP ||
      Rf_length(Zs) != Rf_length(groups)) Rf_error("Invalid Gaussian reduction input.");
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  double work = 0.0;
  guarded([&]() -> SEXP {
    const std::size_t n = Rf_nrows(tail);
    const auto terms = read_terms(Zs, groups, n);
    auto built = bt::reduced::build(n, Rf_nrows(R_x), Rf_ncols(R_x), REAL(R_x), REAL(qy), Rf_asReal(rss),
                                    Rf_asReal(log_weight), REAL(tail), terms, Rf_asReal(limit));
    work = built.work;
    if (built.complete) {
      SEXP plan = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(built.plan.size()));
      SET_VECTOR_ELT(out, 0, plan);
      std::copy(built.plan.begin(), built.plan.end(), REAL(plan));
    }
    return out;
  });
  SET_VECTOR_ELT(out, 1, Rf_ScalarReal(work));
  UNPROTECT(1);
  return out;
}

// One column per draw: the integrated log likelihood, or a draw of every
// innovation from its conditional law with the random numbers of R.
extern "C" SEXP bt_gaussian_values(SEXP plan_, SEXP beta, SEXP sd, SEXP loadings, SEXP effects) {
  if (TYPEOF(plan_) != REALSXP || !Rf_isMatrix(beta) || !Rf_isMatrix(loadings) || TYPEOF(beta) != REALSXP ||
      TYPEOF(loadings) != REALSXP || TYPEOF(sd) != REALSXP || Rf_ncols(beta) != Rf_length(sd) ||
      Rf_ncols(loadings) != Rf_length(sd)) Rf_error("Invalid Gaussian reduction draws.");
  const bool draw = Rf_asLogical(effects) == TRUE;
  const int draws = Rf_length(sd);
  std::size_t size = 1;
  guarded([&]() -> SEXP {
    const Plan plan(REAL(plan_), Rf_xlength(plan_));
    if (plan.p != static_cast<std::size_t>(Rf_nrows(beta)) || plan.loads > static_cast<std::size_t>(Rf_nrows(loadings)))
      throw std::domain_error("The draws do not match the Gaussian reduction.");
    if (draw) size = plan.K;
    return R_NilValue;
  });
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(size), draws));
  if (draw) GetRNGstate();
  guarded([&]() -> SEXP {
    const Plan plan(REAL(plan_), Rf_xlength(plan_));
    std::vector<double> state(plan.output());
    for (int i = 0; i < draws; ++i) {
      const std::size_t row = static_cast<std::size_t>(i);
      const double *b = REAL(beta) + row*plan.p, *a = REAL(loadings) + row*Rf_nrows(loadings);
      if (draw) {
        bt::reduced::draw_effects(plan, b, REAL(sd)[i], a, norm_rand, REAL(out) + row*size);
      } else {
        bt::reduced::reduce(plan, a, state.data());
        REAL(out)[i] = bt::reduced::log_density(plan, b, REAL(sd)[i], state.data());
      }
    }
    return out;
  });
  if (draw) PutRNGstate();
  UNPROTECT(1);
  return out;
}

// Normal law of linear combinations of the coefficients theta, with
// beta = multiplier*theta, given everything but the coefficients with a
// Normal prior. One column per draw of theta, of the multiplier, of the
// loadings, and of the precision and linear term of each prior. A
// coefficient with a missing precision stays at its value. 'joint' lists
// groups of columns with the prior precision scale*gram. For a binomial
// likelihood 'effects' holds the innovations of the group effects, and each
// draw is completed by Polya-Gamma weights from their conditional law.
// 'shift' is X'W times an offset of each draw of a Gaussian likelihood.
extern "C" SEXP bt_gaussian_conditional(SEXP likelihood, SEXP theta, SEXP multiplier, SEXP sd, SEXP loadings, SEXP precision,
                                        SEXP linear, SEXP joint, SEXP weights, SEXP effects, SEXP shift) {
  const int p = Rf_nrows(theta), draws = Rf_ncols(theta), count = Rf_ncols(weights), width = Rf_nrows(loadings);
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, 2*count, draws));
  const bool binomial = !Rf_isNull(effects);
  if (binomial) GetRNGstate();
  guarded([&]() -> SEXP {
    struct Joint { const int* columns; std::size_t size; const double *gram, *scale; };
    std::vector<Joint> groups;
    for (int g = 0; g < Rf_length(joint); ++g) {
      SEXP own = VECTOR_ELT(joint, g), columns = bt::r::field(own, "columns");
      groups.push_back({INTEGER(columns), static_cast<std::size_t>(Rf_length(columns)), REAL(bt::r::field(own, "gram")),
                        REAL(bt::r::field(own, "scale"))});
    }
    std::unique_ptr<Rows> rows;
    std::unique_ptr<bt::reduced::WeightLaw> law;
    std::vector<double> eta, omega, own_plan, beta(p);
    if (binomial) {
      rows.reset(new Rows(REAL(likelihood), Rf_xlength(likelihood)));
      law.reset(new bt::reduced::WeightLaw(rows->trials, rows->n));
      omega.resize(rows->n);
      own_plan.assign(rows->plan, rows->plan + rows->length);
    }
    const Plan plan = binomial ? Plan(own_plan.data(), own_plan.size()) : Plan(REAL(likelihood), Rf_xlength(likelihood));
    if (plan.p != static_cast<std::size_t>(p) || plan.loads > static_cast<std::size_t>(width) ||
        (binomial && plan.K != static_cast<std::size_t>(Rf_nrows(effects)))) {
      throw std::domain_error("The draws do not match the Gaussian reduction.");
    }
    bt::r::RNative rng;
    std::vector<double> state(plan.output()), P, h, a(p), A, b, L;
    std::vector<int> moving, place(p);
    const double* before = nullptr;
    for (int i = 0; i < draws; ++i) {
      const std::size_t row = static_cast<std::size_t>(i);
      const double *t = REAL(theta) + row*p, *m = REAL(multiplier) + row*p, *load = REAL(loadings) + row*width;
      const double *own = REAL(precision) + row*p, *center = REAL(linear) + row*p;
      if (binomial) {
        for (int j = 0; j < p; ++j) beta[j] = m[j]*t[j];
        bt::reduced::linear_predictor(*rows, beta.data(), load, REAL(effects) + row*plan.K, eta);
        law->draw(rows->trials, eta.data(), omega.data(), rng);
        bt::reduced::weigh(*rows, rows->k, omega.data(), own_plan.data());
      }
      if (binomial || !before || !std::equal(load, load + plan.loads, before)) {
        bt::reduced::reduce(plan, load, state.data());
        if (!std::isfinite(state[state.size() - 2])) throw std::domain_error("The covariance of the group effects is not representable.");
        bt::reduced::quadratic(plan, state.data(), P, h);
        before = load;
      }
      moving.clear();
      for (int j = 0; j < p; ++j) {
        a[j] = m[j]/REAL(sd)[i];
        place[j] = -1;
        if (!std::isnan(own[j])) {
          place[j] = static_cast<int>(moving.size());
          moving.push_back(j);
        }
      }
      const std::size_t q = moving.size();
      A.assign(q*q, 0.);
      b.assign(q, 0.);
      for (std::size_t k = 0; k < q; ++k) {
        const int j = moving[k];
        double held = 0.;
        for (int e = 0; e < p; ++e) {
          if (place[e] < 0) held += P[j + p*e]*a[e]*t[e];
          else A[k + q*place[e]] = P[j + p*e]*a[j]*a[e];
        }
        A[k + q*k] += own[j];
        const double score = Rf_isNull(shift) ? h[j] : h[j] - REAL(shift)[row*p + j];
        b[k] = a[j]*(score/REAL(sd)[i] - held) + center[j];
      }
      for (const Joint& g : groups) {
        for (std::size_t k = 0; k < g.size; ++k) for (std::size_t l = 0; l < g.size; ++l) {
          const int from = place[g.columns[k]], to = place[g.columns[l]];
          if (from >= 0 && to >= 0) A[from + q*to] += g.scale[i]*g.gram[k + g.size*l];
        }
      }
      // A = L L'. A combination without information has a missing law.
      L = A;
      bool proper = true;
      for (std::size_t k = 0; k < q && proper; ++k) {
        double pivot = L[k + q*k];
        for (std::size_t l = 0; l < k; ++l) pivot -= L[k + q*l]*L[k + q*l];
        proper = pivot > 1e-13*A[k + q*k];
        if (!proper) break;
        L[k + q*k] = std::sqrt(pivot);
        for (std::size_t r = k + 1; r < q; ++r) {
          double sum = L[r + q*k];
          for (std::size_t l = 0; l < k; ++l) sum -= L[r + q*l]*L[k + q*l];
          L[r + q*k] = sum/L[k + q*k];
        }
      }
      auto forward = [&](std::vector<double>& x) {
        for (std::size_t k = 0; k < q; ++k) {
          for (std::size_t l = 0; l < k; ++l) x[k] -= L[k + q*l]*x[l];
          x[k] /= L[k + q*k];
        }
      };
      if (proper) forward(b);
      std::vector<double> x(q);
      for (int c = 0; c < count; ++c) {
        const double* w = REAL(weights) + static_cast<std::size_t>(c)*p;
        double mean = 0., square = 0.;
        for (int j = 0; j < p; ++j) if (place[j] < 0) mean += w[j]*t[j];
        for (std::size_t k = 0; k < q; ++k) x[k] = w[moving[k]];
        if (proper) forward(x);
        for (std::size_t k = 0; k < q; ++k) {
          mean += x[k]*b[k];
          square += x[k]*x[k];
        }
        double* result = REAL(out) + row*2*count + 2*c;
        result[0] = proper ? mean : NA_REAL;
        result[1] = proper ? std::sqrt(square) : NA_REAL;
      }
    }
    return out;
  });
  if (binomial) PutRNGstate();
  UNPROTECT(1);
  return out;
}

// Rows of a binomial likelihood with a logit link and the initial plan.
extern "C" SEXP bt_binomial_rows(SEXP X, SEXP k, SEXP offset, SEXP trials, SEXP Zs, SEXP groups, SEXP limit) {
  if (!Rf_isMatrix(X) || TYPEOF(X) != REALSXP || TYPEOF(k) != REALSXP || TYPEOF(offset) != REALSXP ||
      TYPEOF(trials) != REALSXP || TYPEOF(Zs) != VECSXP || TYPEOF(groups) != VECSXP || Rf_length(Zs) != Rf_length(groups) ||
      Rf_length(k) != Rf_nrows(X) || Rf_length(offset) != Rf_nrows(X) || Rf_length(trials) != Rf_nrows(X))
    Rf_error("Invalid binomial likelihood input.");
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
  double work = 0.0;
  guarded([&]() -> SEXP {
    const std::size_t n = Rf_nrows(X), p = Rf_ncols(X);
    const auto terms = read_terms(Zs, groups, n);
    std::vector<double> R(p*p, 0.0), qy(p, 0.0), tail(n*(p + 1), 0.0);
    for (std::size_t j = 0; j < p; ++j) R[j*(p + 1)] = 1.0;
    auto built = bt::reduced::build(n, p, p, R.data(), qy.data(), 0.0, 0.0, tail.data(), terms, Rf_asReal(limit));
    work = built.work;
    if (built.complete) {
      const auto rows = bt::reduced::weighted_rows(built, n, p, REAL(X), REAL(k), REAL(offset), REAL(trials), terms);
      SEXP value = Rf_allocVector(REALSXP, static_cast<R_xlen_t>(rows.size()));
      SET_VECTOR_ELT(out, 0, value);
      std::copy(rows.begin(), rows.end(), REAL(value));
      const Plan plan(built.plan.data(), built.plan.size());
      SET_VECTOR_ELT(out, 2, Rf_ScalarReal(static_cast<double>(plan.output())));
    }
    return out;
  });
  SET_VECTOR_ELT(out, 1, Rf_ScalarReal(work));
  UNPROTECT(1);
  return out;
}

// The integrated likelihood at given weights, for tests.
extern "C" SEXP bt_binomial_plan(SEXP rows_, SEXP weights) {
  if (TYPEOF(rows_) != REALSXP || TYPEOF(weights) != REALSXP) Rf_error("Invalid binomial likelihood input.");
  std::size_t length = 0;
  guarded([&]() -> SEXP {
    const Rows rows(REAL(rows_), Rf_xlength(rows_));
    if (rows.n != static_cast<std::size_t>(Rf_length(weights))) throw std::domain_error("Supply one weight per row.");
    length = rows.length;
    return R_NilValue;
  });
  SEXP out = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(length)));
  guarded([&]() -> SEXP {
    const Rows rows(REAL(rows_), Rf_xlength(rows_));
    bt::reduced::weigh(rows, rows.k, REAL(weights), REAL(out));
    return out;
  });
  UNPROTECT(1);
  return out;
}

extern "C" SEXP bt_polya_gamma(SEXP n, SEXP trials, SEXP c) {
  const int count = Rf_asInteger(n);
  const double b = Rf_asReal(trials), x = Rf_asReal(c);
  SEXP out = PROTECT(Rf_allocVector(REALSXP, count));
  GetRNGstate();
  guarded([&]() -> SEXP {
    bt::r::RNative rng;
    const int terms = bt::polya::terms(b);
    for (int i = 0; i < count; ++i) REAL(out)[i] = bt::polya::draw(b, x, terms, rng);
    return out;
  });
  PutRNGstate();
  UNPROTECT(1);
  return out;
}
