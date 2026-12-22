// The BayesTools JAGS module: Gaussian mixed models in reduced form.
//   state <- btreduce(loadings[], plan[])
//   zero   ~ dbtreduced(beta[], sd, state[], plan[])
// JAGS keeps 'state' until a loading changes, so that a move of the
// coefficients or of the residual SD costs one quadratic form. The group
// effects are drawn afterwards from their exact conditional law.
#define R_NO_REMAP
#include "gaussian_reduced.h"

#include <distribution/VectorDist.h>
#include <function/VectorFunction.h>
#include <module/Module.h>
#include <util/nainf.h>

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Random.h>

#include <cstdio>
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
  Reduce() : VectorFunction("btreduce", 2) {}
  bool checkParameterFixed(std::vector<bool> const& mask) const override { return mask[1]; }
  bool checkParameterLength(const Lengths& len) const override {
    return len[0] > 0 && len[1] >= bt::reduced::kHeader;
  }
  unsigned long length(const Lengths& len, const Args& arg) const override {
    return Plan(arg[1], len[1]).output();
  }
  void evaluate(double* value, const Args& arg, const Lengths& len) const override {
    const Plan plan(arg[1], len[1]);
    if (len[0] < plan.loads) throw std::domain_error("Missing covariance loadings.");
    bt::reduced::reduce(plan, arg[0], value);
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

class BayesToolsModule final : public jags::Module {
public:
  BayesToolsModule() : jags::Module("BayesTools") {
    insert(new Reduce);
    insert(new Reduced);
  }
  ~BayesToolsModule() override {
    unload();
    for (auto* f : functions()) delete f;
    for (auto* d : distributions()) delete d;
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
    std::vector<bt::reduced::Term> terms;
    for (int b = 0; b < Rf_length(Zs); ++b) {
      SEXP Z = VECTOR_ELT(Zs, b), g = VECTOR_ELT(groups, b);
      if (!Rf_isMatrix(Z) || TYPEOF(Z) != REALSXP || TYPEOF(g) != INTSXP ||
          static_cast<std::size_t>(Rf_nrows(Z)) != n || static_cast<std::size_t>(Rf_length(g)) != n)
        throw std::domain_error("Every random term needs one design row and group per observation.");
      const int count = *std::max_element(INTEGER(g), INTEGER(g) + n);
      terms.push_back({REAL(Z), INTEGER(g), static_cast<std::size_t>(Rf_ncols(Z)), static_cast<std::size_t>(count)});
    }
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
