// The BayesTools JAGS module: Gaussian mixed models in reduced form.
//   state <- btreduce(loadings[], plan[], size)
//   zero   ~ dbtreduced(beta[], sd, state[], plan[])
// JAGS keeps 'state' until a loading changes, so that a move of the
// coefficients or of the residual SD costs one quadratic form. The group
// effects are drawn afterwards from their exact conditional law.
//
// Other likelihoods are Gaussian given latent variables (latent_rows.h), the
// weights of all rows followed by their linear terms:
//   latent ~ dbtlatent(start[], shape)
//   plan  <- btweigh(latent[], rows[])
//   effect ~ dbteffects(beta[], sd, loadings[], plan[], index[])
// The latent variables have a sampler of their own, which also updates the
// shape parameter of the likelihood. The group effects have no observed
// descendant, so that JAGS draws them after each iteration.
//
//   z ~ dbtbetalogit(a, b)
// is the logit of a Beta(a, b) variable. Its density is log-concave for any
// shapes, and no value rounds to zero or one.
//
//   mu ~ dbtflat(c), sd ~ dbtreciprocal(c), shape ~ dbtgammashape(c)
// are the improper Jeffreys priors with the densities c, c/sd and
// c sqrt(trigamma(shape) - 1/shape). They have no draws, so that a chain needs
// a start and data that depend on the parameter.
#define R_NO_REMAP
#include "r_native_rng.h"
#include "group_quadrature.h"
#include "latent_shape.h"
#include "normal_sweep.h"
#include "row_nodes.h"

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

// One element of a vector. Without a node for each element, the vector can be
// a table of all configurations of the gates.
class Element final : public jags::VectorFunction {
public:
  Element() : VectorFunction("btelement", 2) {}
  bool checkParameterLength(const Lengths& len) const override { return len[0] > 0 && len[1] == 1; }
  bool checkParameterValue(const Args& arg, const Lengths& len) const override { return arg[1][0] >= 1. && arg[1][0] <= static_cast<double>(len[0]); }
  unsigned long length(const Lengths&, const Args&) const override { return 1; }
  void evaluate(double* value, const Args& arg, const Lengths&) const override { *value = arg[0][static_cast<std::size_t>(arg[1][0] - 1.)]; }
};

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
  // See `reduce()` for the cached state.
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
  // MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
  // BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
  // same quantities.
  //' Normal coordinates of an active g prior
  //'
  //' Maps the open coordinates of a structured regression prior through `btgram`.
  //'
  //' @name Gram::evaluate
  //' @section Model and estimand of the active prior:
  //' For the selected columns \eqn{S}, `man/structured-laws.Rd` uses
  //' \eqn{G=X^\top X/n} from centered predictors. Before the common scale
  //' factor, the target is \eqn{u_S\sim N(0,G_{SS}^{-1})} and \eqn{u_{S^c}=0}.
  //'
  //' @section Derivation:
  //' 1. `whiten` receives gated standard normal coordinates in `arg[0]`.
  //'    It selects the nonzero entries and factors the corresponding
  //'    principal submatrix of `arg[1]` as \eqn{G_{SS}=LL^\top}.
  //' 2. Solve \eqn{L^\top u_S=z_S}. The covariance is
  //'    \eqn{L^{-\top}L^{-1}}. The inverse map has Jacobian \eqn{|L|},
  //'    giving the precision normalizer \eqn{|G_{SS}|^{1/2}} in coefficient units.
  //'
  //' @section What must not change:
  //' * Subset the precision before solving and retain zeros elsewhere.
  //'   The normal prior is already on the innovations.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * Exact: `maths/checks/gaussian.wl`
  //' * Numerical: `tests/testthat/test-shared-g.R`
  //'
  //' @param value Destination for transformed coordinates.
  //' @param arg Gated innovations and Gram matrix.
  //' @param len Argument lengths.
  //' @return Writes one coefficient per coordinate before scaling.
  //' @noRd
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
  // See `bt_gaussian_loglik()` and `bt_latent_gaussian()` for the observed factor.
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
  // See `bt_latent_gaussian()` for the weighted plan.
  void evaluate(double* value, const Args& arg, const Lengths& len) const override {
    const Rows rows(arg[1], len[1]);
    if (2*rows.n != len[0]) throw std::domain_error("Supply one weight and linear term per row.");
    bt::reduced::weigh(rows, arg[0] + rows.n, arg[0], value);
  }
};

// The latent variables of all rows. The samplers below draw them, and the
// shape with them, from their conditional law given everything else. No
// other sampler uses the density of this node.
class Latent final : public jags::VectorDist {
public:
  Latent() : VectorDist("dbtlatent", 2) {}
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  bool checkParameterLength(const Lengths& len) const override { return len[0] > 0 && len[0] % 2 == 0 && len[1] == 1; }
  bool checkParameterValue(const Args& par, const Lengths& len) const override {
    return finite(par[0], len[0]) && par[1][0] > 0. && std::isfinite(par[1][0]);
  }
  unsigned long length(const Lengths& len) const override { return len[0]; }
  // See `bt_latent_gaussian()` for the augmentation. This only checks support.
  double logDensity(const double* x, jags::PDFType, const Args&, const Lengths& len) const override {
    return std::all_of(x, x + len[0]/2, [](double w) { return w >= 0.; }) && finite(x, len[0]) ? 0. : JAGS_NEGINF;
  }
  // See `bt_latent_gaussian()` for the initial values.
  void randomSample(double* x, const Args& par, const Lengths& len, jags::RNG*) const override {
    std::copy(par[0], par[0] + len[0], x);
  }
  void support(double* lower, double* upper, const Args&, const Lengths& len) const override {
    std::fill(lower, lower + len[0]/2, 0.);
    std::fill(lower + len[0]/2, lower + len[0], JAGS_NEGINF);
    std::fill(upper, upper + len[0], JAGS_POSINF);
  }
};

// The group effects given everything else. They enter no other density.
class Effects final : public jags::VectorDist {
public:
  Effects() : VectorDist("dbteffects", 5) {}
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  bool checkParameterLength(const Lengths& len) const override {
    return len[0] > 0 && len[1] == 1 && len[2] > 0 && len[3] >= bt::reduced::kHeader && len[4] > 0;
  }
  bool checkParameterValue(const Args& par, const Lengths& len) const override {
    return finite(par[0], len[0]) && par[1][0] > 0. && std::isfinite(par[1][0]) && finite(par[2], len[2]);
  }
  unsigned long length(const Lengths& len) const override { return len[4]; }
  // See `bt_latent_gaussian()` for the reporting node with no likelihood contribution.
  double logDensity(const double*, jags::PDFType, const Args&, const Lengths&) const override { return 0.; }
  // See `bt_gaussian_effects()` for the conditional draw.
  void randomSample(double* x, const Args& par, const Lengths& len, jags::RNG* rng) const override {
    const Plan plan(par[3], len[3]);
    if (plan.p != len[0] || plan.loads > len[2] || plan.K != len[4]) throw std::domain_error("Inconsistent group effects.");
    bt::reduced::draw_effects(plan, par[0], par[1][0], par[2], [rng] { return rng->normal(); }, x);
  }
  void support(double* lower, double* upper, const Args&, const Lengths& len) const override {
    std::fill(lower, lower + len[4], JAGS_NEGINF);
    std::fill(upper, upper + len[4], JAGS_POSINF);
  }
};

// Draws the group effects given the latent variables, the shape given the
// linear predictor, and then the latent variables given both. The effects are
// not a part of the state, so that all other samplers use the likelihood with
// integrated effects.
class LatentSampler final : public jags::Sampler {
  jags::GraphView* view_;
  const jags::Node *beta_, *sd_, *loading_, *plan_, *rows_, *shape_;
  bt::reduced::RowLaw law_;
  std::vector<bt::reduced::CountMemory> memories_;
  std::unique_ptr<bt::ShapeStep> step_;
  bool adapt_ = true;

public:
  LatentSampler(jags::GraphView* view, const jags::StochasticNode* zero, const jags::Graph& graph)
      : Sampler(view), view_(view), beta_(zero->parents()[0]), sd_(zero->parents()[1]),
        loading_(zero->parents()[2]->parents()[0]), plan_(zero->parents()[3]), rows_(plan_->parents()[1]),
        shape_(view->nodes()[0]->parents()[1]), law_(Rows(rows_->value(0), rows_->length())),
        memories_(jags::nchain(view)) {
    if (view->nodes().size() > 1) step_.reset(new bt::ShapeStep(view->nodes()[1], shape_, graph, jags::nchain(view)));
  }
  std::string name() const override { return "BayesTools::LatentRows"; }
  bool isAdaptive() const override { return true; }
  void adaptOff() override {
    adapt_ = false;
    for (auto& own : memories_) own.finish();
  }
  bool checkAdaptation() const override { return true; }
  // MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
  // BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
  // same quantities.
  //' Update of the latent rows and their shape
  //'
  //' Advances one chain for `bt_latent_gaussian()` when its row variables
  //' have their own sampler.
  //'
  //' @name LatentSampler::update
  //' @section Model and estimand of the latent update:
  //' Condition on the regression parameters, loadings and scale \eqn{s}.
  //' As in `man/bt_latent_gaussian.Rd`, innovations \eqn{z\sim N(0,I)}
  //' give predictor \eqn{\eta=o+X\beta+sZA z}. Given this predictor and
  //' shape \eqn{a}, the independent rows have the declared binomial,
  //' Poisson, negative binomial or Student likelihoods \eqn{f_i}.
  //' For an augmentation \eqn{\lambda} with joint row densities \eqn{g_i}
  //' integrating to \eqn{f_i}, the intended invariant density of the stored
  //' state is proportional to
  //' \deqn{\pi(v)\int \varphi(z)\prod_i g_i(y_i,\lambda_i\mid\eta_i,a(v),s)\,dz.}
  //' Here \eqn{v} is the prior coordinate determining the shape, omitted
  //' for fixed or absent shape. The approximation limits of the row draws
  //' apply to this target.
  //'
  //' @section Derivation:
  //' 1. `draw_effects()` restores `effects` from the full conditional
  //'    given the old `plan`, as in `bt_gaussian_effects()`. This restores
  //'    the joint law of \eqn{(z,v,\lambda)}. `linear_predictor()` forms `eta`.
  //' 2. Discard the old rows. Integrating out \eqn{\lambda} leaves
  //'    \eqn{\pi(v)\prod_i f_i(y_i\mid\eta_i,a(v),s)} at fixed \eqn{z}.
  //'    `step_` makes a slice update with this invariant density. For a
  //'    coordinate with nonnegative lower support set \eqn{v=e^t}, so the
  //'    log target in \eqn{t} is
  //'    \deqn{\log\pi(e^t)+t+\sum_i\log f_i(y_i\mid\eta_i,a(e^t),s).}
  //'    The Jacobian concerns the prior coordinate. The shape itself is
  //'    evaluated deterministically from that coordinate.
  //' 3. `law_.draw` regenerates the latent variables given `eta` and the
  //'    updated shape. Multiplying the marginal by this conditional restores
  //'    the joint density for exact row draws. `view_` retains the weights,
  //'    linear terms and any updated coordinate in `value`. Discarding the
  //'    temporary innovations gives the marginal in the definition.
  //'
  //' @section What must not change:
  //' * Refresh the rows after the shape step, even when the shape stays put.
  //' * Keep the temporary draw separate from the reported innovations.
  //'   Approximate row laws do not imply exact posterior invariance.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * Exact: `maths/checks/gaussian-scores.wl`
  //' * Numerical: `tests/testthat/test-latent-sampler.R`
  //'
  //' @param chain Index of the chain.
  //' @param rng Random generator for that chain.
  //' @return Updates the stochastic nodes of the chain in place.
  //' @noRd
  void update(unsigned int chain, jags::RNG* rng) override {
    const Rows rows(rows_->value(chain), rows_->length());
    const double sd = *sd_->value(chain);
    double shape = *shape_->value(chain);
    std::vector<double> effects(rows.K), eta, value(2*rows.n);
    if (rows.K) {
      const Plan plan(plan_->value(chain), plan_->length());
      bt::reduced::draw_effects(plan, beta_->value(chain), sd, loading_->value(chain), [rng] { return rng->normal(); }, effects.data());
    }
    bt::reduced::linear_predictor(rows, beta_->value(chain), sd, loading_->value(chain), effects.data(), eta);
    if (step_) {
      const auto next = step_->draw(chain, rows, eta, sd, adapt_, *rng);
      shape = next.shape;
      value.push_back(next.coordinate);
    }
    law_.draw(rows, eta.data(), sd, bt::reduced::Shape(shape), value.data(), value.data() + rows.n, *rng, memories_[chain], adapt_);
    view_->setValue(value, chain);
  }
};

class LatentFactory final : public jags::SamplerFactory {
public:
  std::string name() const override { return "BayesTools::LatentRows"; }
  std::vector<jags::Sampler*> makeSamplers(std::list<jags::StochasticNode*> const& nodes, jags::Graph const& graph) const override {
    std::vector<jags::Sampler*> out;
    for (jags::StochasticNode* node : nodes) if (node->distribution()->name() == "dbtlatent") {
      std::vector<jags::StochasticNode*> own = {node};
      for (jags::StochasticNode* other : nodes) if (other != node) {
        const jags::GraphView below(std::vector<jags::StochasticNode*>{other}, graph);
        const auto& children = below.stochasticChildren();
        if (std::find(children.begin(), children.end(), node) == children.end()) continue;
        if (own.size() > 1 || children.size() > 1) {
          throw std::runtime_error("The shape of the likelihood needs one parameter that nothing else depends on");
        }
        own.push_back(other);
      }
      auto* view = new jags::GraphView(own, graph, own.size() > 1);
      const jags::StochasticNode* zero = nullptr;
      for (const jags::StochasticNode* child : view->stochasticChildren()) {
        if (child->distribution()->name() == "dbtreduced") zero = child;
      }
      if (zero) out.push_back(new LatentSampler(view, zero, graph));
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
  // See `BetaLogit::randomSample()` for the change of variables.
  double logDensity(double z, jags::PDFType, Args const& par, const double*, const double*) const override {
    if (!std::isfinite(z)) return JAGS_NEGINF;
    const double a = par[0][0], b = par[1][0];
    const double kernel = z > 0. ? -b*z - (a + b)*std::log1p(std::exp(-z)) : a*z - (a + b)*std::log1p(std::exp(z));
    return kernel + std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b);
  }
  // MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
  // BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
  // same quantities.
  //' Draw on the logit scale of a beta law
  //'
  //' Supplies `dbtbetalogit` draws for beta priors in `bt_regression()`.
  //'
  //' @name BetaLogit::randomSample
  //' @section Model and estimand of the beta logit:
  //' For \eqn{p\sim\mathrm{Beta}(a,b)}, \eqn{a,b>0}, draw
  //' \eqn{z=\log[p/(1-p)]} in the coordinates of `man/bt_bridge.Rd`.
  //'
  //' @section Derivation:
  //' 1. Take independent unit-rate gamma draws \eqn{X,Y} with shapes
  //'    \eqn{a,b} from `par`. Set \eqn{p=X/(X+Y)}, \eqn{t=X+Y}.
  //'    The inverse Jacobian is \eqn{t}. The joint density factors as
  //'    \deqn{\frac{p^{a-1}(1-p)^{b-1}}{B(a,b)}\frac{t^{a+b-1}e^{-t}}{\Gamma(a+b)}.}
  //' 2. `x` holds \eqn{\log X}. Subtracting \eqn{\log Y} gives the logit.
  //'    Since \eqn{dp/dz=p(1-p)}, `logDensity` uses
  //'    \deqn{az-(a+b)\log(1+e^z)-\log B(a,b).}
  //'    For positive \eqn{z}, extract \eqn{z} from the logarithm.
  //'
  //' @section What must not change:
  //' * Use independent gamma draws. Include the logit Jacobian exactly once.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * Exact: `maths/checks/gaussian-scores.wl`
  //' * Numerical: `tests/testthat/test-laws.R`
  //'
  //' @param par Positive beta shapes.
  //' @param rng Chain random generator.
  //' @return A real log odds draw.
  //' @noRd
  double randomSample(Args const& par, const double*, const double*, jags::RNG* rng) const override {
    const double x = bt::budget::log_gamma_draw(par[0][0], *rng);
    return x - bt::budget::log_gamma_draw(par[1][0], *rng);
  }
};

class Improper final : public jags::ScalarDist {
  double (*log_density_)(double);
public:
  Improper(const char* name, jags::Support support, double (*log_density)(double)) : ScalarDist(name, 1, support), log_density_(log_density) {}
  bool checkParameterValue(Args const& par) const override { return par[0][0] > 0. && std::isfinite(par[0][0]); }
  bool canBound() const override { return false; }
  // See `prior_jeffreys()` for the three improper densities.
  double logDensity(double x, jags::PDFType, Args const& par, const double*, const double*) const override {
    return std::isfinite(x) ? std::log(par[0][0]) + log_density_(x) : JAGS_NEGINF;
  }
  double randomSample(Args const&, const double*, const double*, jags::RNG*) const override {
    throw std::runtime_error("A parameter with an improper prior has no data or no start");
  }
};

double flat(double) { return 0.; }
double reciprocal(double x) { return x > 0. ? -std::log(x) : JAGS_NEGINF; }
// Half the logarithm of trigamma(x) - 1/x, by its expansion for a large x
double gamma_shape(double x) {
  if (!(x > 0.)) return JAGS_NEGINF;
  if (x < 1e-8) return -std::log(x);
  if (x > 50.) return .5*std::log1p((1./3. - (1./15. - 1./(21.*x*x))/(x*x))/x) - .5*std::log(2.) - std::log(x);
  double sum = -1./x, y = x;
  for (; y < 20.; ++y) sum += 1./(y*y);
  const double u = 1./(y*y);
  sum += 1./y + .5*u + u/y*(1./6. - u*(1./30. - u*(1./42. - u/30.)));
  return .5*std::log(sum);
}

class BayesToolsModule final : public jags::Module {
public:
  BayesToolsModule() : jags::Module("BayesTools") {
    insert(new Element);
    insert(new Reduce);
    insert(new Reduced);
    insert(new Gram);
    insert(new Weigh);
    insert(new Latent);
    insert(new Effects);
    insert(new bt::rows::Predict);
    insert(new bt::rows::Density);
    insert(new bt::rows::Normals);
    insert(new BetaLogit);
    insert(new Improper("dbtflat", jags::DIST_UNBOUNDED, flat));
    insert(new Improper("dbtreciprocal", jags::DIST_POSITIVE, reciprocal));
    insert(new Improper("dbtgammashape", jags::DIST_POSITIVE, gamma_shape));
    insert(new LatentFactory);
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

std::vector<bt::reduced::Term> read_terms(SEXP Zs, SEXP groups, SEXP copies, std::size_t n) {
  if (TYPEOF(copies) != INTSXP || Rf_length(copies) != Rf_length(Zs)) throw std::domain_error("Invalid copies of a random term.");
  std::vector<bt::reduced::Term> terms;
  for (int b = 0; b < Rf_length(Zs); ++b) {
    SEXP Z = VECTOR_ELT(Zs, b), g = VECTOR_ELT(groups, b);
    if (!Rf_isMatrix(Z) || TYPEOF(Z) != REALSXP || TYPEOF(g) != INTSXP ||
        static_cast<std::size_t>(Rf_nrows(Z)) != n || static_cast<std::size_t>(Rf_length(g)) != n)
      throw std::domain_error("Every random term needs one design row and group per observation.");
    const int count = *std::max_element(INTEGER(g), INTEGER(g) + n), own = INTEGER(copies)[b];
    if (own < 1 || Rf_ncols(Z) % own || (own > 1 && count > 1)) throw std::domain_error("Invalid copies of a random term.");
    terms.push_back({REAL(Z), INTEGER(g), static_cast<std::size_t>(Rf_ncols(Z)), static_cast<std::size_t>(count),
                     static_cast<std::size_t>(own)});
  }
  return terms;
}

}  // namespace

// Zs: weighted designs, groups: integer rows, sizes: groups per term. 'tail'
// holds the whitened residual and the orthonormal basis of the predictors.
// See `bt_gaussian()` for the sufficient statistics.
extern "C" SEXP bt_gaussian_plan(SEXP R_x, SEXP qy, SEXP rss, SEXP log_weight, SEXP tail, SEXP Zs, SEXP groups,
                                 SEXP copies, SEXP limit) {
  if (!Rf_isMatrix(R_x) || !Rf_isMatrix(tail) || TYPEOF(Zs) != VECSXP || TYPEOF(groups) != VECSXP ||
      Rf_length(Zs) != Rf_length(groups)) Rf_error("Invalid Gaussian reduction input.");
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  double work = 0.0;
  guarded([&]() -> SEXP {
    const std::size_t n = Rf_nrows(tail);
    const auto terms = read_terms(Zs, groups, copies, n);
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
// See `bt_gaussian_loglik()` and `bt_gaussian_effects()` for the two outputs.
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

// Normal law of combinations of the coefficients theta, with
// beta = multiplier*theta, given everything but the coefficients with a
// Normal prior, under several configurations of the priors. The first three
// arguments and the loadings have one column per draw. 'precision', 'linear'
// and 'value' describe the prior of each coefficient as it is in the draw,
// and under a closed and an open gate, in three matrices one after another. A
// coefficient with a missing precision stays at its value. A configuration is
// a column of 'states', which select one of these priors (-1, 0, 1), with a
// column of 'weights' for its combination, of theta or, if 'multiplied', of
// beta. 'joint' lists groups of columns
// with the prior precision scale*gram. For a likelihood with latent variables
// 'effects' holds the innovations of the group effects and 'shape' its shape
// parameter, and each draw is completed by latent variables from their
// conditional law. 'given' has these variables instead for rows that are
// Gaussian: their precisions times sd^2, and below them those times the
// response. 'shift' is X'W times an
// offset of each draw of a Gaussian likelihood. Returns the mean, the SD and
// the logarithm of the marginal likelihood, up to a term that is common to
// all configurations. A flat prior has a density of one.
// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Conditional coefficient contrasts and configuration weights
//'
//' Computes the normal law and integrated likelihood used by
//' `.configuration_laws()` for `bt_gaussian_ordinate()` and `bt_gaussian_inclusion()`.
//'
//' @section Model and estimand of a conditional contrast:
//' For each draw, condition on scales, other gate states, any latent rows
//' and held coefficients. Write \eqn{\beta_j=m_j\theta_j}. In each configuration
//' \eqn{c}, let \eqn{u} contain the free coordinates of \eqn{\theta}, with
//' normal prior \eqn{N(\mu,Q^{-1})}, allowing separate flat directions.
//' Use the Gaussian likelihood \eqn{L} with group innovations integrated out.
//' As in `man/bt_gaussian_ordinate.Rd`, the targets are the conditional
//' mean and SD of \eqn{v^\top\theta} under the normalized product and
//' the relative log mass
//' \deqn{\log\int L(y\mid\beta)\pi_c(u)\,du}
//' up to common terms, before gate probabilities. For a contrast of products
//' use \eqn{v_j=m_j w_j}, otherwise \eqn{v_j=w_j}. A single non-normal prior
//' can be applied later to a normalized likelihood.
//'
//' @section Derivation:
//' 1. For latent rows, reconstruct `eta` from the draw including `effects`,
//'    draw `omega` conditional on it, then integrate the effects anew.
//'    For supplied Gaussian rows `given` contains \eqn{w_i,k_i=w_i y_i}
//'    with \eqn{w_i} equal to the row precision times \eqn{s^2}.
//'    `quadratic()` supplies `P` and `h`. For an additional offset in a
//'    model without random terms subtract `shift` \eqn{=X^\top W o_{\rm extra}}
//'    from `h`. Set `score` \eqn{d=(h-\mathrm{shift})/s}.
//' 2. `states` selects current, closed or open priors. Missing `precision`
//'    holds the coordinate at `value`. Write \eqn{\beta/s=f+D u}, with
//'    `held` \eqn{f} zero on `moving` and columns of \eqn{D} the corresponding
//'    coordinate vectors times `a` \eqn{=m/s}. Expanding
//'    \eqn{d^\top(f+Du)-(f+Du)^\top P(f+Du)/2} gives the likelihood terms.
//' 3. Add the prior. `Q` for a joint block uses `scale` times the active
//'    principal submatrix of `gram` plus diagonal precisions. Joint priors
//'    are centered. Independent normals contribute `linear` \eqn{=Q\mu}.
//'    Before factorization the posterior precision and score are
//'    \deqn{A=D^\top P D+Q,\qquad b=D^\top(d-Pf)+Q\mu.}
//' 4. Factor \eqn{A=LL^\top}. `forward` overwrites `b` with
//'    \eqn{t=L^{-1}b} and `x` with \eqn{L^{-1}v_{\rm moving}}.
//'    Completing the square gives \eqn{u\sim N(L^{-\top}t,A^{-1})}.
//'    Thus `mean` adds \eqn{x^\top t} to the held contrast and `square`
//'    is \eqn{x^\top x}. The integration Jacobian is \eqn{|L|^{-1}}.
//' 5. The proper normal constants cancel the corresponding factors
//'    of \eqn{\sqrt{2\pi}}. With \eqn{Q_+} restricted to proper directions,
//'    `log_mass` minus `log_det` is
//'    \deqn{f^\top d-\tfrac12 f^\top Pf+\tfrac12[\log|Q_+|-\mu^\top Q\mu+\|t\|^2]-\log|L|.}
//'    A unit flat density would add \eqn{\log(2\pi)/2} per flat coordinate.
//'    Common factors cancel across configurations. For a temporary flat
//'    coordinate `.configuration_laws()` restores that factor with the
//'    integral against its actual prior.
//'
//' @section What must not change:
//' * Compare configurations within the same draw. Keep the held likelihood
//'   terms and both determinants. The gate prior enters in R.
//' * Integrate in coordinate units. The multiplier acts on the likelihood
//'   and optionally the contrast. It contributes no extra density factor.
//' * A singular posterior is unavailable. A held contrast has SD zero.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * Exact: `maths/checks/gaussian.wl`
//' * Numerical: `tests/testthat/test-maths-gaussian.R`
//'
//' @param likelihood Reduction plan or rows.
//' @param theta,multiplier Coordinates and their multipliers by draw.
//' @param sd,loadings Residual scales and relative factors.
//' @param precision,linear,value Prior precisions, scores and held values by state.
//' @param states,weights Configuration selectors and contrast columns.
//' @param joint Columns, Gram matrices and scales of joint priors.
//' @param effects,shift Innovations for augmentation or extra offset scores.
//' @param multiplied Whether the contrast is in product units.
//' @param shape,given Shapes for augmentation or supplied Gaussian row terms.
//' @return Three rows per configuration with mean, SD and relative log mass
//'   by draw, missing for an unresolved factorization.
//' @noRd
extern "C" SEXP bt_gaussian_conditional(SEXP likelihood, SEXP theta, SEXP multiplier, SEXP sd, SEXP loadings, SEXP precision,
                                        SEXP linear, SEXP value, SEXP states, SEXP weights, SEXP joint, SEXP effects, SEXP shift,
                                        SEXP multiplied, SEXP shape, SEXP given) {
  const int p = Rf_nrows(theta), draws = Rf_ncols(theta), count = Rf_ncols(states), width = Rf_nrows(loadings);
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, 3*count, draws));
  const bool known = !Rf_isNull(given), latent = !Rf_isNull(effects) || known, of_beta = Rf_asLogical(multiplied) == TRUE;
  if (latent) GetRNGstate();
  guarded([&]() -> SEXP {
    struct Joint { const int* columns; std::size_t size; const double *gram, *scale; };
    std::vector<Joint> groups;
    std::vector<char> grouped(p, 0);
    for (int g = 0; g < Rf_length(joint); ++g) {
      SEXP own = VECTOR_ELT(joint, g), columns = bt::r::field(own, "columns");
      groups.push_back({INTEGER(columns), static_cast<std::size_t>(Rf_length(columns)), REAL(bt::r::field(own, "gram")),
                        REAL(bt::r::field(own, "scale"))});
      for (int j = 0; j < Rf_length(columns); ++j) grouped[INTEGER(columns)[j]] = 1;
    }
    std::unique_ptr<Rows> rows;
    std::unique_ptr<bt::reduced::RowLaw> law;
    std::vector<double> eta, omega, own_plan, beta(p);
    if (latent) {
      rows.reset(new Rows(REAL(likelihood), Rf_xlength(likelihood)));
      law.reset(new bt::reduced::RowLaw(*rows));
      omega.resize(2*rows->n);
      own_plan.assign(rows->plan, rows->plan + rows->length);
    }
    bt::reduced::CountMemory memory;
    const Plan plan = latent ? Plan(own_plan.data(), own_plan.size()) : Plan(REAL(likelihood), Rf_xlength(likelihood));
    if (plan.p != static_cast<std::size_t>(p) || plan.loads > static_cast<std::size_t>(width) ||
        (known ? 2*rows->n != static_cast<std::size_t>(Rf_nrows(given)) || Rf_ncols(given) != draws :
         latent && plan.K != static_cast<std::size_t>(Rf_nrows(effects)))) {
      throw std::domain_error("The draws do not match the Gaussian reduction.");
    }
    bt::r::RNative rng;
    std::vector<double> state(plan.output()), P, h, a(p), score(p), held(p), A, Q, b, x;
    std::vector<int> moving, place(p);
    const double* before = nullptr;
    // The lower Cholesky factor in place, and the logarithm of its determinant
    const auto factorize = [](std::vector<double>& M, std::size_t q, double& log_det) {
      log_det = 0.;
      for (std::size_t k = 0; k < q; ++k) {
        const double scale = M[k + q*k];
        double pivot = scale;
        for (std::size_t l = 0; l < k; ++l) pivot -= M[k + q*l]*M[k + q*l];
        if (!(pivot > 1e-13*scale)) return false;
        pivot = std::sqrt(pivot);
        log_det += std::log(pivot);
        M[k + q*k] = pivot;
        for (std::size_t r = k + 1; r < q; ++r) {
          double sum = M[r + q*k];
          for (std::size_t l = 0; l < k; ++l) sum -= M[r + q*l]*M[k + q*l];
          M[r + q*k] = sum/pivot;
        }
      }
      return true;
    };
    const auto forward = [&](std::vector<double>& v) {
      const std::size_t q = v.size();
      for (std::size_t k = 0; k < q; ++k) {
        for (std::size_t l = 0; l < k; ++l) v[k] -= A[k + q*l]*v[l];
        v[k] /= A[k + q*k];
      }
    };
    const std::size_t block = static_cast<std::size_t>(p)*draws;
    const auto predictor = [&](std::size_t row) {
      const double *t = REAL(theta) + row*p, *m = REAL(multiplier) + row*p;
      for (int j = 0; j < p; ++j) beta[j] = m[j]*t[j];
      bt::reduced::linear_predictor(*rows, beta.data(), REAL(sd)[row], REAL(loadings) + row*width, REAL(effects) + row*plan.K, eta);
    };
    if (latent && !known) for (int i = 0; i < draws; ++i) {
      predictor(i);
      law->prepare(*rows, eta.data(), bt::reduced::Shape(REAL(shape)[i]), memory);
    }
    for (int i = 0; i < draws; ++i) {
      const std::size_t row = static_cast<std::size_t>(i);
      const double *m = REAL(multiplier) + row*p, *load = REAL(loadings) + row*width;
      const double s = REAL(sd)[i];
      if (latent) {
        if (known) {
          std::copy_n(REAL(given) + row*omega.size(), omega.size(), omega.begin());
        } else {
          predictor(row);
          law->draw(*rows, eta.data(), s, bt::reduced::Shape(REAL(shape)[i]), omega.data(), omega.data() + rows->n, rng, memory, false);
        }
        bt::reduced::weigh(*rows, omega.data() + rows->n, omega.data(), own_plan.data());
      }
      if (latent || !before || !std::equal(load, load + plan.loads, before)) {
        bt::reduced::reduce(plan, load, state.data());
        if (!std::isfinite(state[state.size() - 2])) throw std::domain_error("The covariance of the group effects is not representable.");
        bt::reduced::quadratic(plan, state.data(), P, h);
        before = load;
      }
      for (int j = 0; j < p; ++j) {
        a[j] = m[j]/s;
        score[j] = (Rf_isNull(shift) ? h[j] : h[j] - REAL(shift)[row*p + j])/s;
      }
      for (int c = 0; c < count; ++c) {
        const int* choice = INTEGER(states) + static_cast<std::size_t>(c)*p;
        const double* w = REAL(weights) + static_cast<std::size_t>(c)*p;
        const auto weight = [&](int j) { return of_beta ? w[j]*m[j] : w[j]; };
        const auto at = [&](SEXP values, int j) { return REAL(values)[block*(choice[j] + 1) + row*p + j]; };
        double mean = 0., square = 0., log_mass = 0., log_det;
        moving.clear();
        for (int j = 0; j < p; ++j) {
          const double own = at(precision, j);
          held[j] = 0.;
          place[j] = -1;
          if (std::isnan(own)) {
            held[j] = a[j]*at(value, j);
            mean += weight(j)*at(value, j);
          } else {
            place[j] = static_cast<int>(moving.size());
            moving.push_back(j);
            if (own > 0.) {
              if (!grouped[j]) log_mass += .5*std::log(own);
              log_mass -= .5*at(linear, j)*at(linear, j)/own;
            }
          }
        }
        const std::size_t q = moving.size();
        A.assign(q*q, 0.);
        b.assign(q, 0.);
        x.resize(q);
        for (int j = 0; j < p; ++j) {
          double fixed = 0.;
          for (int e = 0; e < p; ++e) if (held[e] != 0.) fixed += P[j + p*e]*held[e];
          if (place[j] < 0) {
            log_mass += held[j]*(score[j] - .5*fixed);
            continue;
          }
          const std::size_t k = place[j];
          b[k] = a[j]*(score[j] - fixed) + at(linear, j);
          for (std::size_t l = 0; l < q; ++l) A[k + q*l] = P[j + p*moving[l]]*a[j]*a[moving[l]];
          A[k + q*k] += at(precision, j);
        }
        bool proper = true;
        for (const Joint& g : groups) {
          std::vector<int> own;
          for (std::size_t k = 0; k < g.size; ++k) if (place[g.columns[k]] >= 0) own.push_back(static_cast<int>(k));
          const std::size_t r = own.size();
          Q.resize(r*r);
          for (std::size_t k = 0; k < r; ++k) for (std::size_t l = 0; l < r; ++l) {
            Q[k + r*l] = g.scale[i]*g.gram[own[k] + g.size*own[l]];
            A[place[g.columns[own[k]]] + q*place[g.columns[own[l]]]] += Q[k + r*l];
            if (k == l) Q[k + r*k] += at(precision, g.columns[own[k]]);
          }
          proper = proper && factorize(Q, r, log_det);
          log_mass += log_det;
        }
        // A combination without information has a missing law.
        proper = proper && factorize(A, q, log_det);
        double* result = REAL(out) + 3*(row*count + c);
        if (!proper) {
          std::fill(result, result + 3, NA_REAL);
          continue;
        }
        forward(b);
        for (std::size_t k = 0; k < q; ++k) x[k] = weight(moving[k]);
        forward(x);
        for (std::size_t k = 0; k < q; ++k) {
          mean += x[k]*b[k];
          square += x[k]*x[k];
          log_mass += .5*b[k]*b[k];
        }
        result[0] = mean;
        result[1] = std::sqrt(square);
        result[2] = log_mass - log_det;
      }
    }
    return out;
  });
  if (latent) PutRNGstate();
  UNPROTECT(1);
  return out;
}

// Rows of a likelihood with latent variables and the initial plan.
// See `bt_latent_gaussian()` for the initial row plan.
extern "C" SEXP bt_latent_rows(SEXP X, SEXP family, SEXP y, SEXP offset, SEXP trials, SEXP Zs, SEXP groups, SEXP copies,
                               SEXP limit) {
  if (!Rf_isMatrix(X) || TYPEOF(X) != REALSXP || TYPEOF(y) != REALSXP || TYPEOF(offset) != REALSXP ||
      TYPEOF(trials) != REALSXP || TYPEOF(Zs) != VECSXP || TYPEOF(groups) != VECSXP || Rf_length(Zs) != Rf_length(groups) ||
      Rf_length(y) != Rf_nrows(X) || Rf_length(offset) != Rf_nrows(X) || Rf_length(trials) != Rf_nrows(X))
    Rf_error("Invalid input of a likelihood with latent variables.");
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
  double work = 0.0;
  guarded([&]() -> SEXP {
    const std::size_t n = Rf_nrows(X), p = Rf_ncols(X);
    const auto terms = read_terms(Zs, groups, copies, n);
    std::vector<double> R(p*p, 0.0), qy(p, 0.0), tail(n*(p + 1), 0.0);
    for (std::size_t j = 0; j < p; ++j) R[j*(p + 1)] = 1.0;
    auto built = bt::reduced::build(n, p, p, R.data(), qy.data(), 0.0, 0.0, tail.data(), terms, Rf_asReal(limit));
    work = built.work;
    if (built.complete) {
      const auto rows = bt::reduced::weighted_rows(built, n, p, static_cast<bt::reduced::Family>(Rf_asInteger(family)),
                                                   REAL(X), REAL(y), REAL(offset), REAL(trials), terms);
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

// The integrated likelihood given latent variables, the weights of all rows
// followed by their linear terms, for tests.
// See `bt_latent_gaussian()` for the conditional row statistics.
extern "C" SEXP bt_latent_plan(SEXP rows_, SEXP latent) {
  if (TYPEOF(rows_) != REALSXP || TYPEOF(latent) != REALSXP) Rf_error("Invalid latent variables.");
  std::size_t length = 0;
  guarded([&]() -> SEXP {
    const Rows rows(REAL(rows_), Rf_xlength(rows_));
    if (2*rows.n != static_cast<std::size_t>(Rf_length(latent))) throw std::domain_error("Supply one weight and linear term per row.");
    length = rows.length;
    return R_NilValue;
  });
  SEXP out = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(length)));
  guarded([&]() -> SEXP {
    const Rows rows(REAL(rows_), Rf_xlength(rows_));
    bt::reduced::weigh(rows, REAL(latent) + rows.n, REAL(latent), REAL(out));
    return out;
  });
  UNPROTECT(1);
  return out;
}

// Draws of the latent variables given one linear predictor, one column per
// draw, for tests.
// See `bt_latent_gaussian()` for the row draws.
extern "C" SEXP bt_latent_draws(SEXP rows_, SEXP eta, SEXP sd, SEXP shape, SEXP count) {
  if (TYPEOF(rows_) != REALSXP || TYPEOF(eta) != REALSXP) Rf_error("Invalid linear predictor.");
  const int states = Rf_isMatrix(eta) ? Rf_ncols(eta) : 1, draws = Rf_asInteger(count)*states, n = Rf_length(eta)/states;
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, 2*n, draws));
  GetRNGstate();
  guarded([&]() -> SEXP {
    const Rows rows(REAL(rows_), Rf_xlength(rows_));
    if (rows.n != static_cast<std::size_t>(n)) throw std::domain_error("Supply one linear predictor per row.");
    const bt::reduced::RowLaw law(rows);
    const bt::reduced::Shape own(Rf_asReal(shape));
    bt::r::RNative rng;
    bt::reduced::CountMemory memory;
    for (int j = 0; j < states; ++j) law.prepare(rows, REAL(eta) + static_cast<std::size_t>(j)*n, own, memory);
    for (int i = 0; i < draws; ++i) {
      double* x = REAL(out) + static_cast<std::size_t>(i)*2*n;
      law.draw(rows, REAL(eta) + static_cast<std::size_t>(i % states)*n, Rf_asReal(sd), own, x, x + n, rng, memory, false);
    }
    return out;
  });
  PutRNGstate();
  UNPROTECT(1);
  return out;
}

// Log likelihood of each row at its linear predictor without the terms that
// do not depend on it, its derivative and minus its second derivative, and
// the sum with the terms of the shape, for tests.
// See `bt_latent_gaussian()` for the row laws and `bt_shape_ordinate()` for the shape profile.
extern "C" SEXP bt_latent_values(SEXP rows_, SEXP eta, SEXP sd, SEXP shape) {
  if (TYPEOF(rows_) != REALSXP || TYPEOF(eta) != REALSXP) Rf_error("Invalid linear predictor.");
  const int n = Rf_length(eta);
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, n, 4));
  guarded([&]() -> SEXP {
    using namespace bt::reduced;
    const Rows rows(REAL(rows_), Rf_xlength(rows_));
    if (rows.n != static_cast<std::size_t>(n)) throw std::domain_error("Supply one linear predictor per row.");
    const Shape own(Rf_asReal(shape));
    const double* x = REAL(eta);
    double sum = NA_REAL;
    if (rows.family == Family::kNegBinomial || rows.family == Family::kStudent) {
      ShapeProfile likelihood(rows);
      likelihood.load(rows, x, Rf_asReal(sd));
      sum = likelihood(own.value);
    }
    for (int i = 0; i < n; ++i) {
      REAL(out)[i] = row_log_likelihood(rows.family, rows.y[i], rows.trials[i], x[i], Rf_asReal(sd), own);
      const auto slope = rows.family == Family::kStudent ? std::make_pair(NA_REAL, NA_REAL) :
                         row_slopes(rows.family, rows.y[i], rows.trials[i], x[i], own);
      REAL(out)[i + n] = slope.first;
      REAL(out)[i + 2*n] = slope.second;
      REAL(out)[i + 3*n] = sum;
    }
    return out;
  });
  UNPROTECT(1);
  return out;
}

// Shapes by draws: log likelihood of the shape parameter given the linear
// predictors in the columns of 'linear'.
// See `bt_shape_ordinate()` for the terms retained in each profile.
extern "C" SEXP bt_shape_values(SEXP rows_, SEXP linear, SEXP sd, SEXP shapes) {
  if (TYPEOF(rows_) != REALSXP || TYPEOF(linear) != REALSXP || TYPEOF(sd) != REALSXP || TYPEOF(shapes) != REALSXP) {
    Rf_error("Invalid shape parameters.");
  }
  const std::size_t n = Rf_nrows(linear), draws = Rf_ncols(linear), count = Rf_length(shapes);
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, count, draws));
  guarded([&]() -> SEXP {
    using namespace bt::reduced;
    const Rows rows(REAL(rows_), Rf_xlength(rows_));
    if (rows.n != n || static_cast<std::size_t>(Rf_length(sd)) != draws) throw std::domain_error("Supply one linear predictor per row.");
    ShapeProfile likelihood(rows);
    for (std::size_t s = 0; s < draws; ++s) {
      likelihood.load(rows, REAL(linear) + n*s, REAL(sd)[s]);
      for (std::size_t k = 0; k < count; ++k) REAL(out)[k + count*s] = likelihood(REAL(shapes)[k]);
    }
    return out;
  });
  UNPROTECT(1);
  return out;
}

// Groups by draws: log likelihood of the rows of each group with its effects
// integrated out. 'linear' has the rows in rows and the draws in columns, each
// term of 'loadings' the draws by axes by axes, and 'rules' the nodes and log
// weights for one, two, ... dimensions.
// See `bt_group_loglik()` in R for the group integral and adaptive rule.
extern "C" SEXP bt_group_loglik(SEXP rows_, SEXP linear, SEXP Zs, SEXP loadings, SEXP group, SEXP sd, SEXP shape, SEXP rules) {
  if (TYPEOF(rows_) != REALSXP || TYPEOF(linear) != REALSXP || TYPEOF(group) != INTSXP || TYPEOF(sd) != REALSXP || TYPEOF(shape) != REALSXP) {
    Rf_error("Invalid group effects.");
  }
  const std::size_t n = Rf_nrows(linear), draws = Rf_ncols(linear);
  int count = 0;
  for (int i = 0; i < Rf_length(group); ++i) count = std::max(count, INTEGER(group)[i]);
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, count, draws));
  guarded([&]() -> SEXP {
    using namespace bt::reduced;
    const Rows rows(REAL(rows_), Rf_xlength(rows_));
    if (rows.n != n || static_cast<std::size_t>(Rf_length(group)) != n) throw std::domain_error("Supply one linear predictor per row.");
    std::vector<std::vector<std::size_t>> members(count);
    for (std::size_t i = 0; i < n; ++i) members.at(INTEGER(group)[i] - 1).push_back(i);
    std::vector<std::vector<Factor>> factor;
    for (const auto& at : members) factor.push_back(factors(rows, at));
    std::vector<std::vector<double>> node, weight;
    for (int r = 0; r < Rf_length(rules); ++r) {
      SEXP rule = VECTOR_ELT(rules, r);
      const int m = Rf_nrows(rule);
      node.emplace_back(REAL(rule), REAL(rule) + m);
      weight.emplace_back(REAL(rule) + m, REAL(rule) + 2*m);
    }
    std::size_t q = 0;
    for (int t = 0; t < Rf_length(Zs); ++t) q += Rf_ncols(VECTOR_ELT(Zs, t));
    GroupQuadrature work;
    for (std::size_t s = 0; s < draws; ++s) {
      const Shape own(REAL(shape)[s]);
      for (int g = 0; g < count; ++g) {
        const auto& at = members[g];
        const std::size_t size = at.size();
        std::vector<double> F(size*q, 0.), eta(size);
        for (std::size_t i = 0; i < size; ++i) {
          eta[i] = REAL(linear)[at[i] + n*s];
          if (!std::isfinite(eta[i])) throw std::domain_error("The linear predictor is not representable.");
        }
        std::size_t first = 0;
        for (int t = 0; t < Rf_length(Zs); ++t) {
          const double *Z = REAL(VECTOR_ELT(Zs, t)), *L = REAL(VECTOR_ELT(loadings, t)) + s;
          const std::size_t k = Rf_ncols(VECTOR_ELT(Zs, t));
          for (std::size_t c = 0; c < k; ++c) for (std::size_t j = 0; j < k; ++j) {
            const double l = L[draws*(j + k*c)];
            if (l != 0.) for (std::size_t i = 0; i < size; ++i) F[i + size*(first + c)] += Z[at[i] + n*j]*l;
          }
          first += k;
        }
        work.load(std::move(F), std::move(eta), q);
        const std::size_t r = work.dimensions();
        if (r > node.size()) throw std::domain_error("The rows of a group have too many effects.");
        static const std::vector<double> none;
        REAL(out)[g + static_cast<std::size_t>(count)*s] =
          work.integrate(rows, at.data(), factor[g], REAL(sd)[s], own, r ? node[r - 1] : none, r ? weight[r - 1] : none);
      }
    }
    return out;
  });
  UNPROTECT(1);
  return out;
}

// Rows: log weight - log SD, mean and precision of each component, for tests.
// See `bt_latent_gaussian()` for the mixture used by the arrival times.
extern "C" SEXP bt_log_gamma_mixture(SEXP nu) {
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, 3, bt::log_gamma::kMost));
  std::fill(REAL(out), REAL(out) + 3*bt::log_gamma::kMost, NA_REAL);
  guarded([&]() -> SEXP {
    const bt::log_gamma::Mixture law(Rf_asReal(nu));
    for (int j = 0; j < law.size; ++j) {
      REAL(out)[3*j] = law.constant[j];
      REAL(out)[3*j + 1] = law.mean[j];
      REAL(out)[3*j + 2] = law.precision[j];
    }
    return out;
  });
  UNPROTECT(1);
  return out;
}

// See `bt_latent_gaussian()` for the Polya-Gamma variables.
extern "C" SEXP bt_polya_gamma(SEXP n, SEXP shape, SEXP c) {
  const int count = Rf_asInteger(n);
  const double b = Rf_asReal(shape), x = Rf_asReal(c);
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
