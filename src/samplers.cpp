// Stage B2 sampler runtime: lifecycle-scoped ScopedPlanFactory, explicit
// bt_proposal_hook_v2 surrogate evaluators, and run-local Record collection.
// Zero dbtplan graph markers and zero thread_local side-channels.
#include <distribution/ScalarDist.h>
#include <graph/Graph.h>
#include <graph/StochasticNode.h>
#include <model/Model.h>
#include <rng/RNG.h>
#include <sampler/GraphView.h>
#include <sampler/Sampler.h>
#include <sampler/SamplerFactory.h>

#include <BayesTools_api.h>
#include "bt_proposal_hook_registry.h"
#include "bt_sampler_runtime.h"
#include "effect_moves.h"
#include "mode_jumps.h"
#include "gaussian_average.h"
#include "gaussian_joint.h"
#include "joint_gates.h"
#include "orbit.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

namespace bt {
using Vec = std::vector<double>;
using jags::GraphView;
using jags::RNG;
using jags::StochasticNode;
constexpr double inf = std::numeric_limits<double>::infinity();

namespace {

struct ChildPlan {
  StochasticNode* child = nullptr;
  ProposalHookPtr hook_entry;
};

struct ViewPlan {
  const GraphView* view = nullptr;
  std::vector<ChildPlan> children;
  bool any_hook = false;
};

ViewPlan build_view_plan(const GraphView* gv) {
  ViewPlan plan;
  plan.view = gv;
  if (!gv) return plan;
  const auto& kids = gv->stochasticChildren();
  plan.children.reserve(kids.size());
  for (StochasticNode* child : kids) {
    ChildPlan cp;
    cp.child = child;
    ProposalHookPtr entry = (child && child->distribution())
        ? lookup_proposal_hook(child->distribution()->name())
        : nullptr;
    if (entry) {
      int32_t expected_n_parents = 0;
      bool is_active = false;
      {
        std::shared_lock<std::shared_mutex> lock(entry->call_mtx);
        is_active = entry->active && entry->hook.evaluate_proposal != nullptr;
        expected_n_parents = entry->hook.expected_n_parents;
      }
      if (is_active) {
        if (!jags::isObserved(child) || !child->isFixed() ||
            child->lowerBound() != nullptr || child->upperBound() != nullptr) {
          throw std::runtime_error("Proposal hook requires a fully observed unbounded stochastic child");
        }
        const auto n_parents = static_cast<int32_t>(child->parents().size());
        if (expected_n_parents > 0 && n_parents != expected_n_parents) {
          throw std::runtime_error("Proposal hook parent arity mismatch");
        }
        cp.hook_entry = std::move(entry);
        plan.any_hook = true;
      }
    }
    plan.children.push_back(std::move(cp));
  }
  return plan;
}

// See `eval_likelihood()` for the paired child scores.
struct ExchangeStep {
  struct Start {
    std::vector<Vec> parents;
    double density = 0.0;
    int32_t used = 0;
  };
  std::vector<Start> start;
  RNG* rng = nullptr;
  bool reverse = false;
  bool simulated = false;
  double correction = 0.0;

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Direction of the auxiliary correction
  //'
  //' Prepare the paired calls in `eval_likelihood()` after choosing a proposal.
  //'
  //' @section Model and estimand of the direction mixture:
  //' Conditional on both endpoints, pair each auxiliary simulation law with
  //' its reverse in the opposite direction. Their joint proposal includes
  //' the direction probability.
  //'
  //' @section Derivation:
  //' 1. Draw `reverse` with probability one half from `chain_rng`.
  //' 2. Share it across all children. Exchanging endpoints and flipping the
  //'    coin preserves its mass, so its log probability ratio is zero.
  //'
  //' @section What must not change:
  //' Do not sample the direction while searching for the proposal or choose
  //' it using an acceptance ratio.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `RoBMA/tests/testthat/test-selection-exchange.R`
  //' * `RoBMA/tests/testthat/test-corrected-sampler.R`
  //' * `maths/checks/sampler-maps.py`
  //' @noRd
  void finish(RNG& chain_rng) {
    rng = &chain_rng;
    reverse = rng->uniform() < 0.5;
  }
};

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Child likelihoods and the domain correction
//'
//' Evaluate the proposal likelihood and optionally pair its endpoints.
//'
//' @section Model and estimand of the domain hook:
//' For a fixed graph view let \eqn{L_c(x)} be the likelihood contribution
//' of child \eqn{c} and \eqn{T_c(x)} its proposal counterpart. The target
//' likelihood is their original product \eqn{\prod_c L_c(x)}. Unhooked
//' children have \eqn{T_c=L_c}.
//'
//' @section Derivation:
//' 1. Without a grid use the graph directly. Otherwise add the children's
//'    log scores, substituting the domain hook only for registered children.
//'    With `step` save each hooked child's parents, density and usage flag
//'    before the graph changes.
//' 2. At the second endpoint the domain receives both parent vectors and
//'    the coin from `ExchangeStep::finish()`. If the parents agree, the
//'    entire child ratio is one. For a deterministic correction return
//' \deqn{D_c=\log\frac{L_c(y)T_c(x)}{L_c(x)T_c(y)}.}
//' 3. For an auxiliary law with forward density \eqn{f_c} and paired
//'    reverse density \eqn{g_c} on common coordinates, `pair.correction`
//'    also includes \eqn{\log(g_c/f_c)}. The domain can cancel unknown
//'    constants algebraically. Conditional independence given endpoints
//'    and direction makes `step.correction` the sum of these log ratios.
//'
//' @section What must not change:
//' Keep `term` deterministic for the proposal. Simulate only at the paired
//' endpoint. Do not retain graph pointers as copies of the old values or
//' accept an unanswered request as a zero correction.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `RoBMA/tests/testthat/test-selection-exchange.R`
//' * `RoBMA/tests/testthat/test-corrected-sampler.R`
//' * `maths/checks/sampler-maps.py`
//' @noRd
double eval_likelihood(const ViewPlan& plan, unsigned int chain, bt_proposal_grid_v1* grid,
                       ExchangeStep* step = nullptr) {
  if (!grid || !plan.any_hook) {
    return plan.view->logLikelihood(chain);
  }
  double sum = 0.0;
  const double* ptr_stack[16];
  int64_t len_stack[16];
  std::vector<const double*> ptr_heap;
  std::vector<int64_t> len_heap;
  if (step && !step->rng) step->start.resize(plan.children.size());
  for (std::size_t c = 0; c < plan.children.size(); ++c) {
    const auto& cp = plan.children[c];
    if (!cp.hook_entry) {
      sum += cp.child->logDensity(chain, jags::PDF_LIKELIHOOD);
      continue;
    }
    std::shared_lock<std::shared_mutex> hlock(cp.hook_entry->call_mtx);
    if (!cp.hook_entry->active || !cp.hook_entry->hook.evaluate_proposal) {
      hlock.unlock();
      sum += cp.child->logDensity(chain, jags::PDF_LIKELIHOOD);
      continue;
    }
    if (!cp.child->checkParentValues(chain)) {
      sum += -inf;
      continue;
    }
    const auto& parents = cp.child->parents();
    const std::size_t n_p = parents.size();
    const double** p_ptrs = (n_p <= 16) ? ptr_stack : (ptr_heap.resize(n_p), ptr_heap.data());
    int64_t* p_lens = (n_p <= 16) ? len_stack : (len_heap.resize(n_p), len_heap.data());
    for (std::size_t k = 0; k < n_p; ++k) {
      p_ptrs[k] = parents[k]->value(chain);
      p_lens[k] = static_cast<int64_t>(parents[k]->length());
    }
    bt_proposal_grid_v1 local;
    bt_exchange_request_v1 pair;
    std::vector<const double*> previous;
    if (step) {
      auto& start = step->start[c];
      local = *grid;
      local.used_surrogate = 0;
      if (!step->rng) {
        start.parents.reserve(n_p);
        for (std::size_t k = 0; k < n_p; ++k)
          start.parents.emplace_back(p_ptrs[k], p_ptrs[k] + p_lens[k]);
      } else {
        if (start.parents.size() != n_p) throw std::runtime_error("Missing exchange endpoint");
        bool changed = false;
        for (std::size_t k = 0; k < n_p; ++k) {
          previous.push_back(start.parents[k].data());
          changed |= !std::equal(start.parents[k].begin(), start.parents[k].end(), p_ptrs[k]);
        }
        if (!changed) {
          grid->used_surrogate |= start.used;
          sum += start.density;
          continue;
        }
        pair = {sizeof(pair), previous.data(), start.density, start.used, step->reverse,
                step->rng, [](void* r) { return static_cast<RNG*>(r)->uniform(); },
                [](void* r) { return static_cast<RNG*>(r)->normal(); }, 0.0, -1};
        local.pair = &pair;
      }
    }
    double term = 0.0;
    bt_error_v1 err{};
    bt_error_init(&err);
    const bt_status_t st = cp.hook_entry->hook.evaluate_proposal(
        cp.hook_entry->hook.user_data,
        cp.child->value(chain),
        static_cast<int64_t>(cp.child->length()),
        p_ptrs,
        p_lens,
        static_cast<int32_t>(n_p),
        step ? &local : grid,
        &term,
        &err);
    hlock.unlock();
    if (st != BT_OK) {
      throw std::runtime_error(err.message[0] ? err.message : "Domain proposal hook evaluation failed");
    }
    if (step) {
      grid->used_surrogate |= local.used_surrogate;
      if (!step->rng) {
        step->start[c].density = term;
        step->start[c].used = local.used_surrogate;
      } else if (std::isfinite(term)) {
        if (pair.simulated < 0) throw std::runtime_error("The domain proposal hook does not support exchange correction");
        step->simulated |= pair.simulated != 0;
        step->correction += pair.correction;
      }
    }
    sum += term;
  }
  if (std::isnan(sum)) {
    throw std::runtime_error("Undefined log likelihood during proposal evaluation");
  }
  return sum;
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Full conditional used in a proposal
//'
//' Combine graph priors with `eval_likelihood()` for slice and finite steps.
//'
//' @section Model and estimand of the conditional log score:
//' Given the rest of the graph, let \eqn{p(x)} be the joint prior factors
//' in the view and \eqn{T(x)} its exact or surrogate likelihood.
//'
//' @section Derivation:
//' 1. Add `lp` and `ll` to obtain \eqn{\log p(x)+\log T(x)} up to a
//'    constant independent of the group.
//' 2. Without a hook or grid the graph supplies the full conditional directly.
//'
//' @section What must not change:
//' Change only the registered likelihood contributions. Keep every prior
//' factor, including priors of dormant parameters.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' * `tests/testthat/test-generic-samplers.R`
//' * `RoBMA/tests/testthat/test-corrected-sampler.R`
//' @noRd
double eval_full_conditional(const ViewPlan& plan, unsigned int chain, bt_proposal_grid_v1* grid) {
  if (!grid || !plan.any_hook) {
    return plan.view->logFullConditional(chain);
  }
  const double lp = plan.view->logPrior(chain);
  const double ll = eval_likelihood(plan, chain, grid);
  const double total = lp + ll;
  if (std::isnan(total)) {
    throw std::runtime_error("Undefined log full conditional during proposal evaluation");
  }
  return total;
}

struct ChainScratch {
  Vec prec;
  Vec loading;
  Vec offset;
  Vec pred;
  Vec block;
  Vec tmp;
  bool verified = false;  // the declared Gaussian likelihood is the one of the graph
};

struct Kernel final : jags::Sampler {
  GraphView* view;
  ResolvedGroup group_spec;
  std::vector<ResolvedEntry> entries;
  SamplerMethod method;
  int dimension;
  bool adaptive = true;
  bool adapt = true;
  bool corrected = false;
  double threshold = 0.0;
  bt_proposal_grid_v1 grid{};
  std::vector<RecordPtr> reports;
  std::vector<Vec> widths;
  std::vector<int> steps;
  // Covariance-adapted principal axes (Welford + cyclic Jacobi in Helmert
  // tangent coordinates) learned during adaptation and frozen on adaptOff().
  struct PcaState {
    int n = 0;
    Vec mean;
    Vec m2;
    Vec vecs;    // dof x dof, column k is eigenvector k
    Vec pwidths; // dof
    bool ready = false;
  };
  bool use_pca = false;
  int pca_dof = 0;
  std::vector<PcaState> pca_states;
  std::vector<GaussianJointWorkspace> workspaces;
  std::vector<ChainScratch> scratches;
  std::vector<std::unique_ptr<GraphView>> local;
  ViewPlan main_plan;
  std::vector<ViewPlan> local_plans;

  bool all_continuous_active(unsigned int chain) const {
    for (auto const& e : entries) {
      if (e.levels == 0 && !e.active(chain)) return false;
    }
    return true;
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Tangent coordinates for adapting a block
  //'
  //' Record scalar and simplex variation for `Kernel::fit_pca()`.
  //'
  //' @section Model and estimand of the continuous block coordinates:
  //' At fixed indicators each Dirichlet vector has unit sum. Estimate its
  //' covariance in the subspace orthogonal to the all-ones vector.
  //'
  //' @section Derivation:
  //' 1. Copy each continuous scalar and omit discrete entries.
  //' 2. For a simplex of length \eqn{m}, `sum_prev` accumulates the first
  //'    \eqn{k} coordinates for \eqn{k=1,\ldots,m-1}. Store
  //' \deqn{u_k=(\sum_{j=1}^k x_j-k x_{k+1})/\sqrt{k(k+1)}.}
  //'    These rows have norm one and sum zero. Each later row is constant
  //'    on the support of an earlier row, so their inner product vanishes.
  //'
  //' @section What must not change:
  //' Use the same entry order in `Kernel::tangent_dir_to_step()`. The
  //' discarded coordinate is constant only on the simplex.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-phase-ab-contracts.R`
  //' * `RoBMA/tests/testthat/test-sampler-ownership.R`
  //' * `maths/checks/sampler-maps.py`
  //' @noRd
  void state_to_tangent(const Vec& x, Vec& u) const {
    int pos = 0;
    for (auto const& e : entries) {
      if (e.levels > 0) continue;
      const int size = static_cast<int>(e.node->length());
      if (size == 1) {
        u[pos++] = x[e.start];
      } else {
        double sum_prev = 0.0;
        for (int k = 1; k < size; ++k) {
          sum_prev += x[e.start + k - 1];
          u[pos++] = (sum_prev - static_cast<double>(k) * x[e.start + k]) /
                     std::sqrt(static_cast<double>(k) * (k + 1));
        }
      }
    }
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Lift a direction to a simplex
  //'
  //' Map a column of the frozen basis to a step for `Kernel::line()`.
  //'
  //' @section Model and estimand of the block direction:
  //' For the row-orthonormal map \eqn{U} in `Kernel::state_to_tangent()`,
  //' a displacement \eqn{w v} in tangent coordinates needs the unique
  //' zero-sum simplex step \eqn{d=U^\top wv}.
  //'
  //' @section Derivation:
  //' 1. For each column entry add `coef` to the first \eqn{k} positions and
  //'    subtract \eqn{k} times that value at position \eqn{k+1}.
  //' 2. Set the last displacement to minus the preceding sum. Since
  //'    \eqn{UU^\top=I}, this recovers the chosen displacement on the plane.
  //'
  //' @section What must not change:
  //' The fixed step scale affects bracketing only. Never renormalize a
  //' proposed position after a line move.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-phase-ab-contracts.R`
  //' * `RoBMA/tests/testthat/test-sampler-ownership.R`
  //' * `maths/checks/sampler-maps.py`
  //' @noRd
  void tangent_dir_to_step(const Vec& vecs, int col, double w, Vec& d) const {
    std::fill(d.begin(), d.end(), 0.0);
    int pos = 0;
    for (auto const& e : entries) {
      if (e.levels > 0) continue;
      const int j = e.start;
      const int size = static_cast<int>(e.node->length());
      if (size == 1) {
        d[j] = w * vecs[static_cast<std::size_t>(pos++) * pca_dof + col];
      } else {
        for (int k = 1; k < size; ++k) {
          const double coef = (w * vecs[static_cast<std::size_t>(pos++) * pca_dof + col]) /
                              std::sqrt(static_cast<double>(k) * (k + 1));
          for (int r = 0; r < k; ++r) d[j + r] += coef;
          d[j + k] -= static_cast<double>(k) * coef;
        }
        double ssum = 0.0;
        for (int r = 0; r < size - 1; ++r) ssum += d[j + r];
        d[j + size - 1] = -ssum;
      }
    }
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Learning slice directions during adaptation
  //'
  //' Choose a basis for `Kernel::sweep()`. This changes proposal widths only.
  //'
  //' @section Model and estimand of the adaptation covariance:
  //' Estimate the covariance of `Kernel::state_to_tangent()` from warm-up
  //' states with every continuous coordinate active. The posterior after
  //' adaptation is conditional on a fixed set of directions.
  //'
  //' @section Derivation:
  //' 1. `Kernel::update()` accumulates `m2` by adding the outer product of
  //'    deviations from the old and new means. Symmetrize, divide by
  //'    \eqn{n-1} and add the common diagonal `ridge` to form `A`.
  //' 2. A Jacobi rotation with tangent `t` solves
  //'    \eqn{t^2+2\,\mathrm{tau}\,t-1=0} to zero the selected off-diagonal.
  //'    Rotate `V` in the same order. Its columns stay orthonormal even
  //'    if the sweep limit is reached.
  //' 3. Use 2.5 times the estimated SD on each axis with the stated width
  //'    bounds. If there are too few observations, retain the previous basis.
  //'
  //' @section What must not change:
  //' Freeze the basis before retained sampling. Width limits must never
  //' restrict the support of a coordinate.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-phase-ab-contracts.R`
  //' * `RoBMA/tests/testthat/test-sampler-ownership.R`
  //' @noRd
  void fit_pca(PcaState& st) const {
    const int m = pca_dof;
    if (m < 2 || st.n < 2 * m + 10) return;
    Vec A(static_cast<std::size_t>(m) * m, 0.0);
    const double inv_n = 1.0 / static_cast<double>(st.n - 1);
    double tr = 0.0;
    for (int r = 0; r < m; ++r) {
      for (int c = 0; c <= r; ++c) {
        const double val = 0.5 * (st.m2[r * m + c] + st.m2[c * m + r]) * inv_n;
        if (!std::isfinite(val)) return;
        A[r * m + c] = val;
        A[c * m + r] = val;
      }
      tr += std::max(0.0, A[r * m + r]);
    }
    const double ridge = 1e-10 * std::max(1.0, tr / static_cast<double>(m));
    for (int r = 0; r < m; ++r) A[r * m + r] += ridge;

    Vec V(static_cast<std::size_t>(m) * m, 0.0);
    for (int r = 0; r < m; ++r) V[r * m + r] = 1.0;

    for (int sweep = 0; sweep < 60; ++sweep) {
      bool changed = false;
      for (int p = 0; p < m - 1; ++p) {
        for (int q = p + 1; q < m; ++q) {
          const double apq = A[p * m + q];
          const double app = A[p * m + p];
          const double aqq = A[q * m + q];
          if (std::abs(apq) <= 1e-14 * std::sqrt(std::max(1e-30, std::abs(app * aqq)))) continue;
          changed = true;
          const double tau = (aqq - app) / (2.0 * apq);
          const double t = (tau >= 0.0 ? 1.0 : -1.0) / (std::abs(tau) + std::hypot(1.0, tau));
          const double cs = 1.0 / std::hypot(1.0, t);
          const double sn = t * cs;
          A[p * m + p] = app - t * apq;
          A[q * m + q] = aqq + t * apq;
          A[p * m + q] = 0.0;
          A[q * m + p] = 0.0;
          for (int r = 0; r < m; ++r) {
            if (r == p || r == q) continue;
            const double arp = A[r * m + p];
            const double arq = A[r * m + q];
            A[r * m + p] = cs * arp - sn * arq;
            A[p * m + r] = A[r * m + p];
            A[r * m + q] = sn * arp + cs * arq;
            A[q * m + r] = A[r * m + q];
          }
          for (int r = 0; r < m; ++r) {
            const double vrp = V[r * m + p];
            const double vrq = V[r * m + q];
            V[r * m + p] = cs * vrp - sn * vrq;
            V[r * m + q] = sn * vrp + cs * vrq;
          }
        }
      }
      if (!changed) break;
    }
    Vec pw(m, 1.0);
    for (int k = 0; k < m; ++k) {
      const double ev = A[k * m + k];
      if (!std::isfinite(ev)) return;
      double w = 2.5 * std::sqrt(std::max(ev, 1e-12));
      if (w < 1e-6) w = 1e-6;
      if (w > 1e6) w = 1e6;
      pw[k] = w;
    }
    st.vecs = std::move(V);
    st.pwidths = std::move(pw);
    st.ready = true;
  }

  Kernel(GraphView* graph, ResolvedGroup grp, const jags::Graph& model,
         const std::shared_ptr<std::vector<RecordPtr>>& collector)
      : Sampler(graph), view(graph), group_spec(std::move(grp)), entries(std::move(group_spec.entries)) {
    method = group_spec.method;
    corrected = group_spec.coarse;
    // GaussianJoint draws the coefficients exactly and slices the others
    const bool slices = std::any_of(entries.begin(), entries.end(), [](const ResolvedEntry& e) {
      return e.role == SamplerRole::kSpread || e.role == SamplerRole::kSlope || e.role == SamplerRole::kParameter;
    });
    adaptive = method != SamplerMethod::kReadout && (method != SamplerMethod::kGaussian || slices) &&
               (method != SamplerMethod::kElliptical || corrected);
    adapt = adaptive;
    threshold = group_spec.min_acceptance;
    grid.struct_size = static_cast<uint32_t>(sizeof(bt_proposal_grid_v1));
    grid.mean_step = group_spec.grid_mean;
    grid.var_step = group_spec.grid_var;
    grid.log_weight_step = group_spec.grid_log_weight;
    grid.max_rules = static_cast<int32_t>(group_spec.max_rules);
    grid.used_surrogate = 0;
    grid.exchange = group_spec.exchange;

    dimension = 0;
    Vec width;
    main_plan = build_view_plan(view);
    local_plans.reserve(entries.size());
    for (auto& e : entries) {
      e.start = dimension;
      if (method != SamplerMethod::kGaussian && method != SamplerMethod::kElliptical &&
          e.role == SamplerRole::kInnovation) {
        local.emplace_back(new GraphView(std::vector<StochasticNode*>{e.node}, model));
        local_plans.push_back(build_view_plan(local.back().get()));
      } else {
        local.emplace_back();
        local_plans.emplace_back();
      }
      for (unsigned long k = 0; k < e.node->length(); ++k) width.push_back(e.scale);
      dimension += static_cast<int>(e.node->length());
    }
    const unsigned int nch = jags::nchain(view);
    const bool together_block = (method == SamplerMethod::kBlock ||
                                 method == SamplerMethod::kGatedBlock ||
                                 method == SamplerMethod::kFactor);
    if (together_block && entries.size() > 1) {
      int dof = 0;
      for (auto const& e : entries) {
        if (e.levels == 0) dof += std::max(1, static_cast<int>(e.node->length()) - 1);
      }
      if (dof >= 2 && dof <= 32) {
        use_pca = true;
        pca_dof = dof;
      }
    }
    const bool needs_gauss_ws = (method == SamplerMethod::kGaussian ||
                                 method == SamplerMethod::kLocation ||
                                 method == SamplerMethod::kCluster ||
                                 method == SamplerMethod::kBias);
    for (unsigned int c = 0; c < nch; ++c) {
      widths.push_back(width);
      if (use_pca) {
        PcaState st;
        st.mean.assign(pca_dof, 0.0);
        st.m2.assign(static_cast<std::size_t>(pca_dof) * pca_dof, 0.0);
        pca_states.push_back(std::move(st));
      }
      if (needs_gauss_ws) {
        workspaces.emplace_back();
        scratches.emplace_back();
      }
      steps.push_back(0);
      int directions = 0;
      for (auto const& e : entries) directions += std::max(1, static_cast<int>(e.node->length()) - 1);
      auto record = std::make_shared<Record>(entries.front().id(), method, static_cast<int>(c), directions);
      reports.push_back(record);
      if (collector) collector->push_back(record);
    }
  }

  std::string name() const override {
    return qualified_method_name(group_spec.ns_prefix, method);
  }
  bool isAdaptive() const override {
    return adaptive;
  }
  void adaptOff() override {
    adapt = false;
    if (use_pca) {
      for (auto& st : pca_states) fit_pca(st);
    }
  }
  bool checkAdaptation() const override { return true; }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Stepping out and shrinking on a line
  //'
  //' Draw along a fixed `direction` in a scalar or block conditional.
  //'
  //' @section Model and estimand of the line slice:
  //' On \eqn{x+t d} let \eqn{f(t)} be the conditional density from
  //' `eval_full_conditional()` or the supplied `collapsed` score, zero outside
  //' the intersection of the coordinate supports. The length factor
  //' \eqn{\|d\|} is constant. The augmented target is uniform under this curve.
  //'
  //' @section Derivation:
  //' 1. Intersect the coordinate bounds in `left` and `right`, allowing either
  //'    sign of \eqn{d_j}. Subtracting a unit exponential from `current`
  //'    gives the log of a uniform height below \eqn{f(0)}.
  //' 2. Align a unit bracket at random and split 31 extra steps uniformly
  //'    between `a` and `b`. Step out until below the height or out of steps.
  //'    From an accepted point the same grid is obtained by translating the
  //'    offset modulo one and transferring the crossed steps between the
  //'    two budgets. This pairing has unit Jacobian and equal probability.
  //' 3. Draw uniformly inside the clipped bracket. Each rejected point cuts
  //'    off the side away from zero. It must also lie beyond the eventual
  //'    accepted point on that side. The reverse path can therefore use the
  //'    same rejected points, brackets and densities. This gives reversibility
  //'    on the slice and hence for the marginal conditional.
  //'
  //' @section What must not change:
  //' A single-node view can omit only terms constant along the line.
  //' Do not reflect, clip or project a trial back into the target support.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-generic-samplers.R`
  //' * `RoBMA/tests/testthat/test-corrected-sampler.R`
  //' @noRd
  void line(Vec& x, const Vec& direction, const Vec& lower, const Vec& upper,
            unsigned int chain, RNG& rng, const std::function<double(const Vec&)>& collapsed = {},
            const ViewPlan* single = nullptr, int focal = 0, bt_proposal_grid_v1* active_grid = nullptr) {
    double left = -inf, right = inf;
    for (int j = 0; j < dimension; ++j) if (direction[j] != 0.0) {
      double a = (lower[j] - x[j]) / direction[j], b = (upper[j] - x[j]) / direction[j];
      left = std::max(left, std::min(a, b));
      right = std::min(right, std::max(a, b));
    }
    if (left > 0.0 || right < 0.0 || !(right > left)) throw std::runtime_error("Invalid line support");
    Vec y = x;
    auto density = [&](double t) {
      if (t <= left || t >= right) return -inf;
      for (int j = 0; j < dimension; ++j) if (direction[j] != 0.0) {
        y[j] = x[j] + t * direction[j];
        if (!(y[j] > lower[j] && y[j] < upper[j])) return -inf;
      }
      if (collapsed) return collapsed(y);
      if (single && single->view) {
        single->view->setValue(&y[focal], 1, chain);
        return eval_full_conditional(*single, chain, active_grid);
      }
      view->setValue(y, chain);
      return eval_full_conditional(main_plan, chain, active_grid);
    };
    double current = collapsed
        ? collapsed(x)
        : eval_full_conditional((single && single->view) ? *single : main_plan, chain, active_grid);
    if (!std::isfinite(current)) throw std::runtime_error("Nonfinite initial full conditional");
    double height = current - rng.exponential();
    double l = -rng.uniform(), r = l + 1.0;
    int a = static_cast<int>(32.0 * rng.uniform()), b = 31 - a;
    while (a-- > 0 && l > left && density(l) > height) --l;
    while (b-- > 0 && r < right && density(r) > height) ++r;
    l = std::max(left, l);
    r = std::min(right, r);
    for (int i = 0; i < 1024; ++i) {
      double t = l + (r - l) * rng.uniform();
      if (density(t) >= height) { x.swap(y); return; }
      if (t < 0.0) l = t; else r = t;
    }
    throw std::runtime_error("Line slice could not resolve the conditional support");
  }

  // Compare the graph to the conditional observation law of `Kernel::gaussian()`.
  void verify_gaussian(const GaussianJointData& d, const std::vector<int>& gates, const Vec& x,
                       std::size_t first_innovation, unsigned int chain) const {
    double graph = 0.0, declared = 0.0;
    const auto& gp = *group_spec.gaussian;
    const Vec& loading = scratches[chain].loading;
    for (const auto* child : view->stochasticChildren()) graph += child->logDensity(chain, jags::PDF_FULL);
    for (std::size_t i = 0; i < d.n; ++i) {
      double residual = d.y[i] - d.offset[i];
      if (gp.clustered) residual -= loading[i] * x[first_innovation + static_cast<std::size_t>(gp.membership[i]) - 1];
      for (std::size_t j = 0; j < d.p; ++j) {
        if (!d.group[j] || gates[d.group[j] - 1]) residual -= d.X[i + j * d.n] * x[j];
      }
      declared += 0.5 * (std::log(d.precision[i] / 6.283185307179586) - residual * residual * d.precision[i]);
    }
    if (!(std::abs(graph - declared) <= 1e-8 * (d.n + std::abs(graph)))) {
      throw std::runtime_error("The declared Gaussian likelihood differs from the model");
    }
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Collapsed Gaussian sweep and conditional restoration
  //'
  //' Update scales, slope, indicators, coefficients and cluster innovations.
  //'
  //' @section Model and estimand of the Gaussian graph block:
  //' Given outside nodes, the observations are independent normals with
  //' mean \eqn{o_i+X_{i,A}\beta_A+l_i z_{c(i)}} and precision `d.precision`.
  //' The active set \eqn{A} follows `gates`. Raw coefficients have independent
  //' normal priors with declared means and SDs, and cluster innovations
  //' \eqn{z_c} are standard normal. Preserve the joint posterior with the
  //' graph priors on the remaining parameters \eqn{\lambda}.
  //'
  //' @section Derivation:
  //' 1. `refresh_base` reads precisions or uses
  //'    \eqn{1/(v_i+\tau^2)} with zero spread under a closed gate. Add any
  //'    slope times its supplied predictor to `offset`. `verify_gaussian`
  //'    compares the conditional log density with the graph at probe states.
  //' 2. `marginal` integrates cluster innovations, adding \eqn{l_c l_c^\top}
  //'    to each cluster covariance. With stacked loadings \eqn{U} and
  //'    diagonal conditional precision \eqn{P}, `gaussian_collapsed()`
  //'    integrates active coefficients as well. The resulting law has
  //' \deqn{E[Y]=o+X_A m_A,\quad V=P^{-1}+UU^\top+X_A\,\mathrm{diag}(s_A^2)X_A^\top.}
  //' 3. Add `prior` to that log density, retaining spread factors that
  //'    depend on a parameter or indicator. Draw the scale gate with
  //'    probability \eqn{1/(1+\exp(\mathrm{off}-\mathrm{on}))}. Refresh a
  //'    dormant spread from its prior and slice active continuous entries
  //'    using `Kernel::line()`. For a slope increment \eqn{t},
  //'    `gaussian_slope()` gives the log likelihood difference
  //'    \eqn{t\,\mathrm{score}-t^2\,\mathrm{information}/2}.
  //' 4. `gaussian_joint_update()` updates coefficient gates and draws the
  //'    coefficients conditionally, including inactive prior draws. Restore
  //'    each innovation given those coefficients with precision
  //'    \eqn{1+l_c^\top P_c l_c} and mean
  //'    \eqn{l_c^\top P_c(y_c-o_c-X_{c,A}\beta_A)/(1+l_c^\top P_c l_c)}.
  //'    Composing these conditional updates preserves the joint posterior.
  //'
  //' @section What must not change:
  //' Use the same transformed slope and observations. Never condition a
  //' collapsed step on the old innovations or restore them before the slabs.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-generic-samplers.R`
  //' * `tests/testthat/test-maths-gaussian-joint.R`
  //' @noRd
  void gaussian(Vec& x, unsigned int chain, RNG& rng) {
    if (!group_spec.gaussian) throw std::runtime_error("Missing GaussianJoint plan");
    const auto& gp = *group_spec.gaussian;
    auto& workspace = workspaces.at(chain);
    auto& scratch = scratches.at(chain);
    const std::size_t p = gp.p;
    const std::size_t m = gp.m;
    if (p == 0 || static_cast<int>(p + m) > dimension ||
        dimension != static_cast<int>(entries.size())) {
      throw std::runtime_error("Invalid Gaussian coefficient layout");
    }
    std::vector<int> gates(m);
    for (std::size_t j = 0; j < m; ++j) {
      gates[j] = static_cast<int>(x[j + p]);
    }
    int last = dimension;
    while (last > static_cast<int>(p + m) && entries[last - 1].role == SamplerRole::kInnovation) --last;
    const bool clustered = last < dimension;
    if (clustered != gp.clustered) {
      throw std::runtime_error("Mismatched Gaussian cluster declaration");
    }
    if (clustered) {
      workspace.clusters.initialize(gp.membership.data(), gp.n, static_cast<std::size_t>(dimension - last));
    }

    int spread = -1, spread_gate = -1, slope = -1;
    for (int j = static_cast<int>(p + m); j < last; ++j) {
      if (entries[j].role == SamplerRole::kSpread && !gp.variance.empty()) spread = j;
      if (entries[j].role == SamplerRole::kSlope && !gp.slope.empty()) slope = j;
    }
    if (spread >= 0 && entries[spread].gate) {
      for (int j = static_cast<int>(p + m); j < last; ++j) if (entries[j].node == entries[spread].gate) spread_gate = j;
      if (spread_gate < 0) throw std::runtime_error("The Gaussian scale needs its indicator in the same group");
    }
    if ((spread < 0) != gp.variance.empty() || (slope < 0) != gp.slope.empty()) {
      throw std::runtime_error("Mismatched Gaussian variance or slope declaration");
    }

    // The likelihood at 'at'. With declared variances and slopes it needs no
    // graph. Other parts are read from the graph, which must hold this state.
    auto refresh_base = [&](const Vec& at) -> GaussianJointData {
      if (spread >= 0) {
        const double tau = spread_gate >= 0 && at[spread_gate] == 0.0 ? 0.0 : at[spread];
        scratch.prec.resize(gp.n);
        for (std::size_t i = 0; i < gp.n; ++i) scratch.prec[i] = 1.0 / (gp.variance[i] + tau * tau);
      } else {
        gp.prec_ref.read(chain, scratch.prec);
      }
      if (scratch.prec.size() != gp.n) throw std::runtime_error("Mismatched Gaussian precision length");
      if (!gp.offset_ref.empty()) {
        gp.offset_ref.read(chain, scratch.offset);
        if (scratch.offset.size() != gp.n) throw std::runtime_error("Mismatched Gaussian offset length");
        for (std::size_t i = 0; i < gp.n; ++i) scratch.offset[i] += gp.fixed_offset[i];
      } else {
        scratch.offset = gp.fixed_offset;
      }
      if (slope >= 0) for (std::size_t i = 0; i < gp.n; ++i) scratch.offset[i] += at[slope] * gp.slope[i];
      if (clustered) {
        if (gp.loading_ref.len == 1) {
          scratch.loading.assign(gp.n, gp.loading_ref.read_scalar(chain));
        } else {
          gp.loading_ref.read(chain, scratch.loading);
          if (scratch.loading.size() != gp.n) throw std::runtime_error("Mismatched Gaussian loading length");
        }
      }
      return GaussianJointData{
          gp.n, gp.p, gp.m, gp.y.data(), gp.X.data(), scratch.prec.data(),
          scratch.offset.data(), gp.mean.data(), gp.sd.data(), gp.group.data()};
    };
    auto marginal = [&](const Vec& at) -> GaussianJointData {
      GaussianJointData d = refresh_base(at);
      return clustered ? workspace.clusters.integrate(d, scratch.loading.data()) : d;
    };
    auto propagate = [&](const Vec& at) { if (spread < 0) view->setValue(at, chain); };
    auto prior = [&](int j, const Vec& at) {
      entries[j].node->setValue(&at[j], 1, chain);
      double value = entries[j].node->logDensity(chain, jags::PDF_FULL);
      // An improper prior of the SD can depend on the share of the clusters,
      // which its indicator changes
      if (entries[j].role == SamplerRole::kParameter || entries[j].role == SamplerRole::kIndicator) {
        for (int k = static_cast<int>(p + m); k < last; ++k) {
          if (entries[k].role == SamplerRole::kSpread) value += entries[k].node->logDensity(chain, jags::PDF_FULL);
        }
      }
      return value;
    };
    if ((spread >= 0 || slope >= 0) && !scratch.verified) {
      verify_gaussian(refresh_base(x), gates, x, static_cast<std::size_t>(last), chain);
      // Also at other values with all indicators on and off, because zeros
      // and closed gates hide a wrong declaration. Steps of odd length avoid
      // values at which different models agree, such as the center of the data.
      Vec at = x;
      for (std::size_t j = 0; j < p; ++j) at[j] += gp.sd[j] * (0.3819 + 0.3517 * (j + 1.0) / p);
      for (int j : {spread, slope}) {
        if (j < 0) continue;
        double low = -inf, high = inf;
        entries[j].node->support(&low, &high, 1, chain);
        const double step = 0.6137 * entries[j].scale;
        at[j] = x[j] + step < high ? x[j] + step : x[j] - step > low ? x[j] - step : x[j] + 0.4271 * ((x[j] - low > high - x[j] ? low : high) - x[j]);
      }
      for (int state : {1, 0}) {
        for (int j = static_cast<int>(p); j < last; ++j) if (entries[j].role == SamplerRole::kIndicator) at[j] = state;
        view->setValue(at, chain);
        verify_gaussian(refresh_base(at), std::vector<int>(m, state), at, static_cast<std::size_t>(last), chain);
      }
      view->setValue(x, chain);
      scratch.verified = true;
    }

    if (adapt) ++steps[chain];
    for (int j = static_cast<int>(p + m); j < last; ++j) {
      auto& e = entries[j];
      auto collapsed = [&](const Vec& at) {
        propagate(at);
        return gaussian_collapsed(marginal(at), gates.data(), workspace) + prior(j, at);
      };
      auto slice = [&](const std::function<double(const Vec&)>& density) {
        Vec d(dimension), lo(dimension), hi(dimension);
        e.node->support(&lo[j], &hi[j], 1, chain);
        double& width = widths[chain][j];
        d[j] = width;
        const double before = x[j];
        line(x, d, lo, hi, chain, rng, density);
        const double target = 3.0 * std::abs(x[j] - before);
        if (adapt && steps[chain] <= 5000 && target > 0.0) width += (target - width) / std::min(100, steps[chain] + 5);
      };
      if (e.role == SamplerRole::kIndicator) {
        x[j] = 0.0;
        double off = collapsed(x);
        x[j] = 1.0;
        double on = collapsed(x);
        if (!std::isfinite(off - on)) throw std::runtime_error("Unresolved Gaussian scale odds");
        if (rng.uniform() >= 1.0 / (1.0 + std::exp(off - on))) { x[j] = 0.0; propagate(x); }
      } else if (e.role == SamplerRole::kSpread || e.role == SamplerRole::kParameter) {
        const bool dormant = j == spread && spread_gate >= 0 ? !e.active_levels.empty() && x[spread_gate] == 0.0 : !e.active(chain);
        if (dormant) {
          e.node->randomSample(&rng, chain);
          x[j] = e.node->value(chain)[0]; propagate(x);
        } else {
          slice(collapsed);
        }
      } else if (j == slope) {
        const double start = x[j];
        const GaussianJointData base = refresh_base(x);
        GaussianJointData d = base;
        const double* z = gp.slope.data();
        if (clustered) {
          d = workspace.clusters.integrate(base, scratch.loading.data());
          scratch.tmp.resize(gp.n);
          workspace.clusters.transform(base, scratch.loading.data(), z, scratch.tmp.data());
          z = scratch.tmp.data();
        }
        const GaussianSlope fit = gaussian_slope(d, z, gates.data(), workspace);
        slice([&](const Vec& at) {
          const double step = at[j] - start;
          return step * (fit.score - .5 * step * fit.information) + prior(j, at);
        });
      } else {
        throw std::runtime_error("Unexpected Gaussian scale coordinate");
      }
    }
    gaussian_joint_update(marginal(x), gp.inclusion.data(), gates.data(), x.data(), rng, workspace);
    if (clustered) {
      GaussianJointData base = refresh_base(x);
      workspace.clusters.restore(base, scratch.loading.data(), gates.data(), x.data(), x.data() + last, rng);
    }
    for (std::size_t j = 0; j < m; ++j) x[j + p] = static_cast<double>(gates[j]);
    view->setValue(x, chain);
  }

  // See `Kernel::fit_working_chart()` for the coordinate map.
  struct BranchFit {
    bool ok = false;
    Vec mode, lower, scale;
    double log_jac = 0.0;
    // Cluster-chart cached terms for exact innovation centering:
    bool has_cluster = false;
    Vec y_pre, X_pre, prec_pre, load_pre, info;
  };

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Finite conditional with optional location transport
  //'
  //' Enumerate a branch or indicator for `Kernel::sweep()`.
  //'
  //' @section Model and estimand of the transported gate probabilities:
  //' At fixed other nodes let \eqn{F_g(x)} be the full or surrogate joint
  //' conditional for state \eqn{g}, including prior odds. Given common
  //' coordinates \eqn{u} and invertible maps \eqn{x=T_g(u)}, the conditional
  //' mass is proportional to \eqn{F_g(T_g(u))|\det T'_g(u)|}.
  //'
  //' @section Derivation:
  //' 1. For branch levels starting at one, hold `center` equal to the
  //'    intercept plus `shift` of the active slopes. Subtract the new shift
  //'    to invert. The translation has unit Jacobian. A plain readout uses
  //'    the original coordinates.
  //' 2. For a binary indicator, optionally hold fixed the normal coordinates
  //'    of `Kernel::fit_working_chart()`. Subtract the active predictor and
  //'    any cluster contribution from `offset` first. Invert the current
  //'    map to form `moves`, then translate innovations by the difference
  //'    of the two cluster means. This triangular translation contributes
  //'    a unit determinant.
  //' 3. Add `jacobian` to the open log score. Normalize `lp` after subtracting
  //'    its maximum and draw a state. The reverse probability is the old
  //'    state's mass in this same list. Multiplying by the corresponding
  //'    target mass gives a symmetric product.
  //' 4. `FiniteReadout` stores normalized probabilities at transition time
  //'    before the draw, outside adaptation.
  //'
  //' @section What must not change:
  //' Include all priors and use the same common coordinates both ways.
  //' The working normal only defines a map, even for nonnormal outcomes.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-generic-samplers.R`
  //' * `tests/testthat/test-cpp20-abi-codec.R`
  //' * `RoBMA/tests/testthat/test-corrected-sampler.R`
  //' * `maths/checks/sampler-maps.py`
  //' @noRd
  void finite(Vec& x, const ResolvedEntry& indicator, unsigned int chain, RNG& rng, Record& report,
              bt_proposal_grid_v1* active_grid = nullptr) {
    const int first = indicator.role == SamplerRole::kBranch ? 1 : 0;
    const int k = indicator.levels, j = indicator.start;
    const ResolvedEntry* intercept = nullptr;
    auto shift = [&](double branch) {
      double result = 0.0;
      for (auto const& e : entries) {
        if (e.role == SamplerRole::kSlope && e.active(branch)) result += x[e.start] * e.shift;
      }
      return result;
    };
    if (first == 1 && method != SamplerMethod::kReadout) {
      for (auto const& e : entries) {
        if (e.role == SamplerRole::kIntercept && e.active(chain) && !jags::isBounded(e.node) &&
            e.node->distribution()->name() == "dnorm") {
          intercept = &e;
        }
      }
    }
    const double center = intercept ? x[intercept->start] + shift(x[j]) : 0.0;
    struct Transport { int i; double closed, open; };
    std::vector<Transport> moves;
    double jacobian = 0.0;
    if (!first && indicator.working && indicator.working->kind != WorkingChartKind::kNone && rng.uniform() < 0.8) {
      const auto& wc = *indicator.working;
      auto& w = workspaces.at(chain);
      auto& scratch = scratches.at(chain);
      const std::size_t n = wc.n;
      const std::size_t p = wc.p;
      if (n == 0 || p == 0) throw std::runtime_error("Invalid working design");
      std::vector<int> index(p, -1), group(p, 0);
      Vec mean(p), sd(p);
      for (const auto& e : entries) {
        if (!e.transport.active || e.gate != indicator.node) continue;
        const int col = e.transport.col - 1;
        if (col < 0 || col >= static_cast<int>(p) || index[col] != -1 || !(e.transport.sd > 0.0)) {
          throw std::runtime_error("Invalid slab coordinate");
        }
        index[col] = e.start;
        mean[col] = e.transport.mean;
        sd[col] = e.transport.sd;
      }
      if (std::find(index.begin(), index.end(), -1) != index.end()) {
        throw std::runtime_error("Missing slab coordinate");
      }

      // Build current offset from informative predictor node or fixed-effect design.
      if (wc.pred_mode == PredictorMode::kFixedDesign) {
        scratch.offset.assign(n, 0.0);
        const std::size_t p_all = wc.fixed_design_terms.size();
        for (std::size_t col = 0; col < p_all; ++col) {
          const auto& term = wc.fixed_design_terms[col];
          const double beta = term.is_fixed ? term.fixed_value : term.node.read_scalar(chain);
          if (beta != 0.0) {
            for (std::size_t h = 0; h < n; ++h) {
              scratch.offset[h] += wc.fixed_design_X[h + col * n] * beta;
            }
          }
        }
      } else {
        wc.predictor_ref.read(chain, scratch.pred);
        if (wc.rows.empty()) {
          if (scratch.pred.size() != n) throw std::runtime_error("Mismatched working predictor length");
          scratch.offset = scratch.pred;
        } else {
          scratch.offset.resize(n);
          for (std::size_t h = 0; h < n; ++h) {
            const int r_idx = wc.rows[h] - 1;
            if (r_idx < 0 || static_cast<std::size_t>(r_idx) >= scratch.pred.size()) {
              throw std::runtime_error("Working predictor row index out of range");
            }
            scratch.offset[h] = scratch.pred[static_cast<std::size_t>(r_idx)];
          }
        }
      }
      if (x[j] == 1.0) {
        for (std::size_t col = 0; col < p; ++col) {
          for (std::size_t h = 0; h < n; ++h) {
            scratch.offset[h] -= wc.X[h + col * n] * x[index[col]];
          }
        }
      }

      Vec offset_in = scratch.offset;
      std::vector<int> innovations;
      Vec raw_loading;
      const bool is_cluster_chart = (wc.kind == WorkingChartKind::kClusterPrec ||
                                     wc.kind == WorkingChartKind::kClusterBlock1x1 ||
                                     wc.kind == WorkingChartKind::kClusterBlockCov);
      if (is_cluster_chart) {
        if (wc.loading_ref.len == 1) {
          raw_loading.assign(n, wc.loading_ref.read_scalar(chain));
        } else {
          wc.loading_ref.read(chain, scratch.tmp);
          raw_loading.resize(n);
          for (std::size_t h = 0; h < n; ++h) {
            const std::size_t idx = (wc.kind == WorkingChartKind::kClusterBlockCov && !wc.rows.empty())
                                        ? static_cast<std::size_t>(wc.rows[h] - 1)
                                        : h;
            raw_loading[h] = scratch.tmp[idx];
          }
        }
        for (const auto& e : entries) {
          if (e.role == SamplerRole::kInnovation) innovations.push_back(e.start);
        }
        w.clusters.initialize(wc.membership.data(), n, innovations.size());
        for (std::size_t i = 0; i < n; ++i) {
          offset_in[i] -= raw_loading[i] * x[innovations[w.clusters.owner[i]]];
        }
      }
      BranchFit bf;
      fit_working_chart(wc, mean, sd, group, offset_in,
                        is_cluster_chart ? &raw_loading : nullptr,
                        innovations, chain, w, scratch, bf);
      auto& fit = w.current;
      Vec z(p);
      if (x[j] == 0.0) {
        for (std::size_t col = 0; col < p; ++col) z[col] = (x[index[col]] - mean[col]) / sd[col];
        gaussian_detail::solve_transpose(fit, z);
        for (std::size_t col = 0; col < p; ++col) {
          moves.push_back({index[col], x[index[col]], mean[col] + bf.scale[col] * (fit.mode[col] + z[col])});
        }
      } else {
        for (std::size_t col = 0; col < p; ++col) z[col] = (x[index[col]] - mean[col]) / bf.scale[col] - fit.mode[col];
        for (std::size_t col = 0; col < p; ++col) {
          double prior = 0.0;
          for (std::size_t h = col; h < p; ++h) prior += fit.lower[h * p + col] * z[h];
          moves.push_back({index[col], mean[col] + sd[col] * prior, x[index[col]]});
        }
      }
      jacobian += bf.log_jac;
      if (bf.has_cluster) {
        Vec shift_vec(innovations.size(), 0.0);
        for (std::size_t i = 0; i < n; ++i) {
          double delta = 0.0;
          for (std::size_t col = 0; col < p; ++col) delta += bf.X_pre[i + col * n] * moves[col].open;
          shift_vec[w.clusters.owner[i]] -= bf.load_pre[i] * bf.prec_pre[i] * delta;
        }
        for (std::size_t col = 0; col < innovations.size(); ++col) {
          const int id = innovations[col];
          const double change = shift_vec[col] / bf.info[col];
          moves.push_back({id, x[id] - x[j] * change, x[id] + (1.0 - x[j]) * change});
        }
      }
    }
    auto set = [&](int state) {
      x[j] = static_cast<double>(state);
      if (intercept) x[intercept->start] = center - shift(x[j]);
      for (auto& move : moves) x[move.i] = state ? move.open : move.closed;
      view->setValue(x, chain);
    };
    Vec lp(k);
    for (int i = 0; i < k; ++i) {
      set(first + i);
      lp[i] = eval_full_conditional(main_plan, chain, active_grid) + (i == 1 ? jacobian : 0.0);
    }
    const double hi = *std::max_element(lp.begin(), lp.end());
    if (!std::isfinite(hi)) throw std::runtime_error("No admissible state in finite sampler");
    double mass = 0.0;
    for (double& v : lp) { v = std::exp(v - hi); mass += v; }
    if (!(mass > 0.0)) throw std::runtime_error("Invalid finite sampler probabilities");
    if (method == SamplerMethod::kReadout && !adapt) {
      if (report.levels != 0 && report.levels != k) {
        throw std::runtime_error("Inconsistent FiniteReadout level count");
      }
      report.levels = k;
      for (double p_val : lp) report.probability.push_back(p_val / mass);
    }
    double u = rng.uniform() * mass;
    int selected = 0;
    while (selected < k - 1 && u >= lp[selected]) u -= lp[selected++];
    set(first + selected);
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Gaussian coordinates for transporting location coefficients
  //'
  //' Build the open-state map used by `Kernel::finite()` and `Kernel::joint_branch_gate()`.
  //'
  //' @section Model and estimand of the working regression:
  //' Given the other coordinates, take a working Gaussian regression of
  //' `wc.y` on `wc.X` with offset `offset_in`, residual covariance \eqn{V}
  //' and optional standard normal cluster effects. Write \eqn{m,s} for slab
  //' means and SDs. Match prior and working posterior standard normal
  //' coordinates while keeping the fitted graph density in the state odds.
  //'
  //' @section Derivation:
  //' 1. Use weighted scalar precisions or whiten residuals and design by the
  //'    fixed or dynamic block Cholesky factors. For `kBlockEig2` rotate by
  //'    \eqn{Q^\top} and scale by \eqn{D^{-1/2}} with
  //'    \eqn{D_{ii}=\lambda_i+a}. The remaining covariance is
  //'    \eqn{I+bvv^\top}, with `ut` \eqn{v=D^{-1/2}u}. Its inverse square
  //'    root is \eqn{I-\alpha vv^\top}, where
  //'    \eqn{\alpha=b/[r(1+r)]}, \eqn{r=\sqrt{1+b v^\top v}}. This acts
  //'    by \eqn{1/r} along \eqn{v} and by one on its orthogonal complement.
  //' 2. Whiten any loadings with the rows. For each cluster save `info`
  //'    \eqn{1+l^\top P l} for pre-integration precision \eqn{P}. Integrate
  //'    the innovation before computing the working regression with
  //'    `gaussian_collapsed()`'s scaled normal equations.
  //' 3. Write \eqn{S=\mathrm{diag}(s)}, \eqn{D_*=\mathrm{diag}(\mathrm{scale})}.
  //'    In coordinates \eqn{D_*^{-1}(\beta-m)} the posterior has `mode`
  //'    \eqn{v_*} and precision \eqn{LL^\top} (`lower`). For shared \eqn{u},
  //' \deqn{\beta_0=m+Su,\qquad \beta_1=m+D_*(v_*+L^{-\top}u).}
  //' 4. Invert the open map by multiplying its centered coordinates by
  //'    \eqn{L^\top}. Since `w.log_scale` is \eqn{\log(s_j/D_{*,jj})},
  //'    `out.log_jac` is the relative log determinant
  //' \deqn{\log|\partial\beta_1/\partial\beta_0|=-\sum_j(\mathrm{log\_scale}_j+\log L_{jj}).}
  //'
  //' @section What must not change:
  //' Use the original slab units and the transpose solve. The offset must
  //' exclude the terms being transported in both directions.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-cpp20-abi-codec.R`
  //' * `RoBMA/tests/testthat/test-sampler-ownership.R`
  //' * `RoBMA/tests/testthat/test-selection-exchange.R`
  //' * `maths/checks/sampler-maps.py`
  //' @noRd
  void fit_working_chart(const WorkingChartData& wc, const Vec& mean, const Vec& sd,
                         const std::vector<int>& group, const Vec& offset_in,
                         const Vec* raw_loading, const std::vector<int>& innovations,
                         unsigned int chain, GaussianJointWorkspace& w, ChainScratch& scratch,
                         BranchFit& out) {
    const std::size_t n = wc.n;
    const std::size_t p = wc.p;
    scratch.offset = offset_in;
    GaussianJointData data{
        n, p, 0, wc.y.data(), wc.X.data(), nullptr, scratch.offset.data(),
        mean.data(), sd.data(), group.data()};
    const bool is_cluster_chart = (wc.kind == WorkingChartKind::kClusterPrec ||
                                   wc.kind == WorkingChartKind::kClusterBlock1x1 ||
                                   wc.kind == WorkingChartKind::kClusterBlockCov);
    if (wc.kind == WorkingChartKind::kScalarPrec) {
      wc.prec_ref.read(chain, scratch.prec);
      for (std::size_t h = 0; h < n; ++h) scratch.prec[h] *= wc.weight[h];
      data.precision = scratch.prec.data();
    } else if (wc.kind == WorkingChartKind::kScalarSeSpread) {
      scratch.prec.resize(n);
      if (wc.use_spread) wc.spread_ref.read(chain, scratch.tmp);
      for (std::size_t h = 0; h < n; ++h) {
        const double sp = wc.use_spread ? (wc.spread_ref.len == 1 ? scratch.tmp[0] : scratch.tmp[h]) : 0.0;
        const double v = wc.se[h] * wc.se[h] + sp * sp;
        scratch.prec[h] = wc.weight[h] / v;
      }
      data.precision = scratch.prec.data();
    } else if (wc.kind == WorkingChartKind::kClusterPrec) {
      wc.prec_ref.read(chain, scratch.prec);
      for (std::size_t h = 0; h < n; ++h) scratch.prec[h] *= wc.weight[h];
      scratch.loading = *raw_loading;
      data.precision = scratch.prec.data();
    } else if (wc.kind == WorkingChartKind::kClusterBlock1x1) {
      scratch.prec.resize(n);
      for (std::size_t h = 0; h < n; ++h) {
        const double v11 = wc.cov_blocks[h].read_scalar(chain);
        scratch.prec[h] = wc.weight[h] / v11;
      }
      scratch.loading = *raw_loading;
      data.precision = scratch.prec.data();
    } else if (wc.kind == WorkingChartKind::kBlockFixedChol) {
      w.whiten.apply(data, wc.fixed_chol.data(), wc.fixed_chol.size());
    } else if (wc.kind == WorkingChartKind::kBlockDynamicCov) {
      scratch.block.clear();
      for (std::size_t h = 0; h < wc.cov_blocks.size(); ++h) {
        const int sz = wc.block_sizes[h];
        scratch.block.push_back(static_cast<double>(sz));
        wc.cov_blocks[h].read(chain, scratch.tmp);
        if (scratch.tmp.size() != static_cast<std::size_t>(sz) * static_cast<std::size_t>(sz)) {
          throw std::runtime_error("Mismatched working covariance block size");
        }
        scratch.block.insert(scratch.block.end(), scratch.tmp.begin(), scratch.tmp.end());
      }
      w.whiten.apply(data, scratch.block.data(), scratch.block.size());
    } else if (wc.kind == WorkingChartKind::kBlockEig2) {
      w.whiten.y.resize(n);
      w.whiten.X.assign(data.X, data.X + n * p);
      w.whiten.unit.assign(n, 1.0);
      for (std::size_t i = 0; i < n; ++i) w.whiten.y[i] = data.y[i] - data.offset[i];
      std::size_t row_off = 0, q_off = 0;
      for (std::size_t h = 0; h < wc.block_sizes.size(); ++h) {
        const std::size_t m = static_cast<std::size_t>(wc.block_sizes[h]);
        const double a = wc.eig_a_refs[h].len > 0 ? wc.eig_a_refs[h].read_scalar(chain) : 0.0;
        const double b = wc.eig_b_refs[h].len > 0 ? wc.eig_b_refs[h].read_scalar(chain) : 0.0;
        const bool has_Q = wc.eig_has_Q[h] != 0;
        const double* Qh = has_Q ? (wc.eig_Q.data() + q_off) : nullptr;
        if (has_Q) q_off += m * m;
        scratch.block.resize(2 * m);
        double* inv_sd = scratch.block.data();
        double* ut = scratch.block.data() + m;
        double gamma = 0.0;
        for (std::size_t i = 0; i < m; ++i) {
          const double dv = wc.eig_lam[row_off + i] + a;
          if (!(dv > 0.0)) throw std::domain_error("Non-positive working variance in eig2 block.");
          const double isd = 1.0 / std::sqrt(dv);
          inv_sd[i] = isd;
          const double ui = wc.eig_u[row_off + i] * isd;
          ut[i] = ui;
          gamma += ui * ui;
        }
        double alpha = 0.0;
        if (b > 0.0 && gamma > 0.0) {
          const double rt = std::sqrt(1.0 + b * gamma);
          alpha = b / (rt * (1.0 + rt));
        }
        auto apply_vec = [&](double* v) {
          if (has_Q) {
            scratch.tmp.resize(m);
            for (std::size_t j = 0; j < m; ++j) {
              const double* col = Qh + j * m;
              double acc = 0.0;
              for (std::size_t i = 0; i < m; ++i) acc += col[i] * v[i];
              scratch.tmp[j] = acc;
            }
            std::copy(scratch.tmp.begin(), scratch.tmp.end(), v);
          }
          double dot = 0.0;
          for (std::size_t i = 0; i < m; ++i) {
            v[i] *= inv_sd[i];
            dot += ut[i] * v[i];
          }
          if (alpha > 0.0) {
            const double coef = alpha * dot;
            for (std::size_t i = 0; i < m; ++i) v[i] -= coef * ut[i];
          }
        };
        apply_vec(w.whiten.y.data() + row_off);
        for (std::size_t col = 0; col < p; ++col) apply_vec(w.whiten.X.data() + row_off + n * col);
        row_off += m;
      }
      data.y = w.whiten.y.data();
      data.X = w.whiten.X.data();
      data.offset = nullptr;
      data.precision = w.whiten.unit.data();
    } else if (wc.kind == WorkingChartKind::kBlockDynamicChol) {
      scratch.block.clear();
      for (std::size_t h = 0; h < wc.cov_blocks.size(); ++h) {
        const int sz = wc.block_sizes[h];
        const std::size_t m = static_cast<std::size_t>(sz);
        scratch.block.push_back(-static_cast<double>(sz));
        wc.cov_blocks[h].read(chain, scratch.tmp);
        if (scratch.tmp.size() != m * (m + 1) / 2) {
          throw std::runtime_error("Mismatched working Cholesky block size");
        }
        const std::size_t base = scratch.block.size();
        scratch.block.resize(base + m * m, 0.0);
        for (std::size_t i = 0; i < m; ++i) {
          const double* row = scratch.tmp.data() + (i * (i + 1)) / 2;
          for (std::size_t j = 0; j <= i; ++j) {
            scratch.block[base + i + m * j] = row[j];
          }
        }
      }
      w.whiten.apply(data, scratch.block.data(), scratch.block.size());
    } else if (wc.kind == WorkingChartKind::kClusterBlockCov) {
      scratch.loading = *raw_loading;
      w.clusters.initialize(wc.membership.data(), n, innovations.size());
      scratch.block.clear();
      for (std::size_t h = 0; h < wc.cov_blocks.size(); ++h) {
        const int sz = wc.block_sizes[h];
        scratch.block.push_back(static_cast<double>(sz));
        wc.cov_blocks[h].read(chain, scratch.tmp);
        if (scratch.tmp.size() != static_cast<std::size_t>(sz) * static_cast<std::size_t>(sz)) {
          throw std::runtime_error("Mismatched cluster working covariance block size");
        }
        scratch.block.insert(scratch.block.end(), scratch.tmp.begin(), scratch.tmp.end());
      }
      w.whiten.apply(data, scratch.block.data(), scratch.block.size(), scratch.loading.data());
      data = w.clusters.integrate(data, scratch.loading.data());
    } else {
      throw std::runtime_error("Unknown working chart kind");
    }

    if (is_cluster_chart && wc.kind != WorkingChartKind::kClusterBlockCov) {
      w.clusters.initialize(wc.membership.data(), n, innovations.size());
      data = w.clusters.integrate(data, scratch.loading.data());
    }

    gaussian_detail::prepare(data, w);
    gaussian_detail::condition(data, w, w.current);
    out.ok = true;
    out.mode = w.current.mode;
    out.lower = w.current.lower;
    out.scale = w.scale;
    out.log_jac = 0.0;
    for (std::size_t col = 0; col < p; ++col) {
      out.log_jac -= w.log_scale[col] + std::log(w.current.lower[col * p + col]);
    }
    if (is_cluster_chart && !innovations.empty()) {
      out.has_cluster = true;
      const bool whitened = (wc.kind == WorkingChartKind::kClusterBlockCov);
      if (whitened) {
        out.y_pre = w.whiten.y;
        out.X_pre = w.whiten.X;
        out.prec_pre = w.whiten.unit;
      } else {
        out.y_pre.resize(n);
        for (std::size_t i = 0; i < n; ++i) out.y_pre[i] = wc.y[i] - offset_in[i];
        out.X_pre = wc.X;
        out.prec_pre = scratch.prec;
      }
      out.load_pre = scratch.loading;
      out.info = w.clusters.information;
    } else {
      out.has_cluster = false;
    }
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Joint branch and gate update
  //'
  //' Enumerate the two gate states for every branch in `Kernel::sweep()`.
  //'
  //' @section Model and estimand of the joint finite conditional:
  //' Let \eqn{b} be the branch and \eqn{g} a binary gate. Condition on other
  //' nodes, a common slab coordinate `u` and centered innovations
  //' `gamma_tilde`. The probability of each cell is its full or surrogate
  //' graph density at the reconstructed state times the map determinant.
  //'
  //' @section Derivation:
  //' 1. Probe each branch with the gate closed. Remove cluster contributions
  //'    from the offset. Use `Kernel::fit_working_chart()` for each distinct
  //'    offset. On a domain failure use the same prior map for both gate states.
  //' 2. Invert the current slab map. For each cluster define `cluster_shift`
  //'    using the pre-integration response and precision,
  //' \deqn{a_{bg}=\frac{l^\top P(y-o_b-gX\beta_{bg})}{1+l^\top P l}.}
  //'    Subtract this from the current innovation, or use zero shift where
  //'    the map has no cluster terms.
  //' 3. Reconstruct each `cell_x` using that cell's slab map and innovation
  //'    \eqn{\tilde\gamma+a_{bg}}. Its triangular derivative leaves only
  //'    `log_jac` of an open working map. Add this to the conditional log
  //'    score, keeping the original state unchanged for the current cell.
  //' 4. Sample the normalized `lp`. The reverse enumeration has the same
  //'    offsets and common coordinates, so the two transition flows equal
  //'    the product of the two cell masses divided by their sum over all cells.
  //'
  //' @section What must not change:
  //' Keep branch-specific offsets, inactive slab priors and all cells.
  //' Innovation centering must use the same rows as the working design.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `RoBMA/tests/testthat/test-phase-ab-regressions.R`
  //' * `maths/checks/sampler-maps.py`
  //' @noRd
  void joint_branch_gate(Vec& x, const ResolvedEntry& branch_entry, const ResolvedEntry& gate_entry,
                         unsigned int chain, RNG& rng, bt_proposal_grid_v1* active_grid = nullptr) {
    const int b_pos = branch_entry.start;
    const int B = branch_entry.levels;
    const int g_pos = gate_entry.start;
    const int b0 = static_cast<int>(std::llround(x[b_pos]));
    const int g0 = static_cast<int>(std::llround(x[g_pos]));
    const auto& wc = *gate_entry.working;
    auto& w = workspaces.at(chain);
    auto& scratch = scratches.at(chain);
    const std::size_t n = wc.n;
    const std::size_t p = wc.p;
    if (n == 0 || p == 0) throw std::runtime_error("Invalid working design");

    std::vector<int> index(p, -1), group(p, 0);
    Vec mean(p), sd(p);
    for (const auto& e : entries) {
      if (!e.transport.active || e.gate != gate_entry.node) continue;
      const int col = e.transport.col - 1;
      if (col < 0 || col >= static_cast<int>(p) || index[col] != -1 || !(e.transport.sd > 0.0)) {
        throw std::runtime_error("Invalid slab coordinate");
      }
      index[col] = e.start;
      mean[col] = e.transport.mean;
      sd[col] = e.transport.sd;
    }
    if (std::find(index.begin(), index.end(), -1) != index.end()) {
      throw std::runtime_error("Missing slab coordinate");
    }

    const bool is_cluster_chart = (wc.kind == WorkingChartKind::kClusterPrec ||
                                   wc.kind == WorkingChartKind::kClusterBlock1x1 ||
                                   wc.kind == WorkingChartKind::kClusterBlockCov);
    std::vector<int> innovations;
    Vec raw_loading;
    if (is_cluster_chart) {
      for (const auto& e : entries) {
        if (e.role == SamplerRole::kInnovation) innovations.push_back(e.start);
      }
      if (wc.loading_ref.len == 1) {
        raw_loading.assign(n, wc.loading_ref.read_scalar(chain));
      } else if (wc.kind == WorkingChartKind::kClusterBlockCov) {
        wc.loading_ref.read(chain, scratch.tmp);
        raw_loading.resize(n);
        for (std::size_t h = 0; h < n; ++h) {
          const std::size_t idx = wc.rows.empty() ? h : static_cast<std::size_t>(wc.rows[h] - 1);
          raw_loading[h] = scratch.tmp[idx];
        }
      } else {
        wc.loading_ref.read(chain, raw_loading);
      }
      w.clusters.initialize(wc.membership.data(), n, innovations.size());
    }

    auto read_offset_gate0 = [&](Vec& out) {
      if (wc.pred_mode == PredictorMode::kFixedDesign) {
        out.assign(n, 0.0);
        const std::size_t p_all = wc.fixed_design_terms.size();
        for (std::size_t col = 0; col < p_all; ++col) {
          const auto& term = wc.fixed_design_terms[col];
          const double beta = term.is_fixed ? term.fixed_value : term.node.read_scalar(chain);
          if (beta != 0.0) {
            for (std::size_t h = 0; h < n; ++h) out[h] += wc.fixed_design_X[h + col * n] * beta;
          }
        }
      } else {
        wc.predictor_ref.read(chain, scratch.pred);
        if (wc.rows.empty()) {
          if (scratch.pred.size() != n) throw std::runtime_error("Mismatched working predictor length");
          out = scratch.pred;
        } else {
          out.resize(n);
          for (std::size_t h = 0; h < n; ++h) {
            const int r_idx = wc.rows[h] - 1;
            if (r_idx < 0 || static_cast<std::size_t>(r_idx) >= scratch.pred.size()) {
              throw std::runtime_error("Working predictor row index out of range");
            }
            out[h] = scratch.pred[static_cast<std::size_t>(r_idx)];
          }
        }
      }
      if (is_cluster_chart) {
        for (std::size_t i = 0; i < n; ++i) {
          out[i] -= raw_loading[i] * x[innovations[w.clusters.owner[i]]];
        }
      }
    };

    std::vector<Vec> offsets(static_cast<std::size_t>(B));
    std::vector<BranchFit> fits(static_cast<std::size_t>(B));
    Vec x_probe = x;
    x_probe[g_pos] = 0.0;
    for (int b = 1; b <= B; ++b) {
      x_probe[b_pos] = static_cast<double>(b);
      view->setValue(x_probe, chain);
      read_offset_gate0(offsets[b - 1]);
      int dup = -1;
      for (int prev = 0; prev < b - 1; ++prev) {
        if (offsets[prev] == offsets[b - 1]) { dup = prev; break; }
      }
      if (dup >= 0) {
        fits[b - 1] = fits[dup];
        continue;
      }
      try {
        fit_working_chart(wc, mean, sd, group, offsets[b - 1],
                          is_cluster_chart ? &raw_loading : nullptr, innovations,
                          chain, w, scratch, fits[b - 1]);
      } catch (const std::domain_error&) {
        BranchFit fb;
        fb.ok = false;
        fb.mode.assign(p, 0.0);
        fb.lower.assign(p * p, 0.0);
        for (std::size_t col = 0; col < p; ++col) fb.lower[col * p + col] = 1.0;
        fb.scale = sd;
        fb.log_jac = 0.0;
        fb.has_cluster = false;
        fits[b - 1] = std::move(fb);
      }
    }

    auto cluster_shift = [&](const BranchFit& bf, int g, const Vec& slab_val, Vec& out) {
      out.assign(innovations.size(), 0.0);
      if (!bf.has_cluster) return;
      for (std::size_t i = 0; i < n; ++i) {
        double resid = bf.y_pre[i];
        if (g == 1) {
          for (std::size_t col = 0; col < p; ++col) resid -= bf.X_pre[i + col * n] * slab_val[col];
        }
        out[w.clusters.owner[i]] += bf.load_pre[i] * bf.prec_pre[i] * resid;
      }
      for (std::size_t c = 0; c < innovations.size(); ++c) out[c] /= bf.info[c];
    };

    // Invert current state (b0, g0, x) -> invariant coordinates (u, gamma_tilde).
    Vec u(p);
    const BranchFit& bf0 = fits.at(static_cast<std::size_t>(b0 - 1));
    if (g0 == 0 || !bf0.ok) {
      for (std::size_t col = 0; col < p; ++col) u[col] = (x[index[col]] - mean[col]) / sd[col];
    } else {
      Vec z(p);
      for (std::size_t col = 0; col < p; ++col) {
        z[col] = (x[index[col]] - mean[col]) / bf0.scale[col] - bf0.mode[col];
      }
      for (std::size_t col = 0; col < p; ++col) {
        double acc = 0.0;
        for (std::size_t h = col; h < p; ++h) acc += bf0.lower[h * p + col] * z[h];
        u[col] = acc;
      }
    }
    Vec gamma_tilde;
    if (is_cluster_chart && !innovations.empty()) {
      Vec cur_slab(p), shift0;
      for (std::size_t col = 0; col < p; ++col) cur_slab[col] = x[index[col]];
      cluster_shift(bf0, g0, cur_slab, shift0);
      gamma_tilde.resize(innovations.size());
      for (std::size_t c = 0; c < innovations.size(); ++c) {
        gamma_tilde[c] = x[innovations[c]] - shift0[c];
      }
    }

    const int n_cells = 2 * B;
    Vec lp(static_cast<std::size_t>(n_cells), -inf);
    std::vector<Vec> cell_x(static_cast<std::size_t>(n_cells));
    Vec slab_val(p), v(p), shift_bg;
    for (int b = 1; b <= B; ++b) {
      const BranchFit& bf = fits[static_cast<std::size_t>(b - 1)];
      for (int g = 0; g < 2; ++g) {
        const int cell = (b - 1) * 2 + g;
        Vec xc = x;
        xc[b_pos] = static_cast<double>(b);
        xc[g_pos] = static_cast<double>(g);
        double log_jac = 0.0;
        if (b == b0 && g == g0) {
          log_jac = (g == 1 && bf.ok) ? bf.log_jac : 0.0;
        } else {
          if (g == 0 || !bf.ok) {
            for (std::size_t col = 0; col < p; ++col) {
              slab_val[col] = mean[col] + sd[col] * u[col];
              xc[index[col]] = slab_val[col];
            }
            log_jac = 0.0;
          } else {
            v = u;
            for (std::size_t col = p; col-- > 0;) {
              double sum = v[col];
              for (std::size_t h = col + 1; h < p; ++h) sum -= bf.lower[h * p + col] * v[h];
              v[col] = sum / bf.lower[col * p + col];
            }
            for (std::size_t col = 0; col < p; ++col) {
              slab_val[col] = mean[col] + bf.scale[col] * (bf.mode[col] + v[col]);
              xc[index[col]] = slab_val[col];
            }
            log_jac = bf.log_jac;
          }
          if (is_cluster_chart && !innovations.empty()) {
            cluster_shift(bf, g, slab_val, shift_bg);
            for (std::size_t c = 0; c < innovations.size(); ++c) {
              xc[innovations[c]] = gamma_tilde[c] + shift_bg[c];
            }
          }
        }
        view->setValue(xc, chain);
        lp[static_cast<std::size_t>(cell)] = eval_full_conditional(main_plan, chain, active_grid) + log_jac;
        cell_x[static_cast<std::size_t>(cell)] = std::move(xc);
      }
    }

    const double hi = *std::max_element(lp.begin(), lp.end());
    if (!std::isfinite(hi)) {
      view->setValue(x, chain);
      throw std::runtime_error("No admissible state in joint finite sampler");
    }
    double mass = 0.0;
    for (double& val : lp) { val = std::exp(val - hi); mass += val; }
    if (!(mass > 0.0)) {
      view->setValue(x, chain);
      throw std::runtime_error("Invalid joint finite sampler probabilities");
    }
    double draw = rng.uniform() * mass;
    int selected = 0;
    while (selected < n_cells - 1 && draw >= lp[static_cast<std::size_t>(selected)]) {
      draw -= lp[static_cast<std::size_t>(selected++)];
    }
    x = std::move(cell_x[static_cast<std::size_t>(selected)]);
    view->setValue(x, chain);
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Reversible sweep over a declared group
  //'
  //' Compose conditional transitions for `Kernel::update()`.
  //'
  //' @section Model and estimand of the sweep proposal:
  //' For fixed outside nodes, use density \eqn{F(x)=p(x)T(x)} with all
  //' graph prior factors \eqn{p} and likelihood `eval_likelihood()`. A
  //' corrected sweep needs a kernel satisfying
  //' \eqn{F(x)q(x,dy)=F(y)q(y,dx)}.
  //'
  //' @section Derivation:
  //' 1. For continuous blocks choose between coordinate lines and a frame.
  //'    When all are active, `pca_ready` permits a random permutation of
  //'    frozen principal axes. Otherwise orthogonalize normal directions in
  //'    scalar and simplex tangent coordinates, reverse the frame with
  //'    probability one half and apply the fixed widths. Inactive coordinates
  //'    remain fixed during these lines. Sparse shapes reduce the probability
  //'    of this route.
  //' 2. On the coordinate route, use `Kernel::line()` for active scalars.
  //'    A slope step can subtract `shift` times that step from the intercept,
  //'    a shear with unit Jacobian. For a simplex choose a uniform pivot and
  //'    visit partners in either cyclic direction with opposite displacements.
  //' 3. For an inactive node, or a sparse simplex chosen for refresh, draw
  //'    from its conditional prior. Forward and reverse prior probabilities
  //'    cancel the prior ratio. Accept with \eqn{\min(1,T(y)/T(x))} or
  //'    directly when the dormant likelihood is declared invariant.
  //' 4. For discrete sites use `Kernel::finite()`. With an eligible pair
  //'    `do_joint_bg` sometimes substitutes `Kernel::joint_branch_gate()`
  //'    at the branch position and omits the separate gate step.
  //' 5. The adjoint of a sequence of reversible updates is that sequence in
  //'    reverse. Pair the two entry orders, the pivot orders and each frame
  //'    with its reverse. Directional blocks have fixed gates during the
  //'    frame. Dormant prior refreshes commute with the active moves when
  //'    the likelihood is invariant. A corrected block must preserve these
  //'    conditions for a single endpoint correction to suffice.
  //'
  //' @section What must not change:
  //' Do not use a fixed systematic coordinate order for a corrected sweep.
  //' Keep gate membership and frame selection probabilities consistent
  //' between paired paths.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-generic-samplers.R`
  //' * `RoBMA/tests/testthat/test-sampler-ownership.R`
  //' * `RoBMA/tests/testthat/test-selection-exchange.R`
  //' * `maths/checks/sampler-maps.py`
  //' @noRd
  void sweep(Vec& x, unsigned int chain, RNG& rng, Record& report,
             bt_proposal_grid_v1* active_grid = nullptr) {
    Vec lo(dimension), hi(dimension), d(dimension);
    std::vector<int> order(entries.size());
    std::iota(order.begin(), order.end(), 0);
    if (rng.uniform() < 0.5) std::reverse(order.begin(), order.end());
    // Locate joint (branch, transported gate) pair and intercept entry if present.
    int branch_idx = -1, joint_gate_idx = -1, intercept_idx = -1;
    for (int idx = 0; idx < static_cast<int>(entries.size()); ++idx) {
      const auto& e = entries[static_cast<std::size_t>(idx)];
      if (e.role == SamplerRole::kBranch && e.levels >= 2) branch_idx = idx;
      if (e.role == SamplerRole::kIntercept && e.node->length() == 1) intercept_idx = idx;
    }
    if (branch_idx >= 0 && method != SamplerMethod::kReadout) {
      for (int idx = 0; idx < static_cast<int>(entries.size()); ++idx) {
        const auto& e = entries[static_cast<std::size_t>(idx)];
        if (e.role != SamplerRole::kIndicator || e.levels != 2 ||
            !e.working || e.working->kind == WorkingChartKind::kNone) continue;
        if (intercept_idx >= 0 && entries[static_cast<std::size_t>(intercept_idx)].gate == e.node) {
          joint_gate_idx = idx;
          break;
        }
        if (joint_gate_idx < 0) joint_gate_idx = idx;
      }
    }
    const bool do_joint_bg = (branch_idx >= 0 && joint_gate_idx >= 0 && rng.uniform() < 0.8);
    const bool together = method == SamplerMethod::kBlock ||
                          method == SamplerMethod::kGatedBlock ||
                          method == SamplerMethod::kFactor;
    bool directional = together && entries.size() > 1;
    bool simplex = false, sparse = false;
    for (auto const& e : entries) {
      if (e.levels) continue;
      e.node->support(lo.data() + e.start, hi.data() + e.start, e.node->length(), chain);
      if (e.node->length() > 1) {
        simplex = true;
        const auto* shape = e.node->parents().front();
        if (shape->isFixed() && shape->length() == e.node->length()) {
          auto alpha = shape->value(chain);
          sparse |= (*std::min_element(alpha, alpha + shape->length()) < 0.5);
        }
      }
    }
    const bool pca_ready = use_pca && pca_states[chain].ready && all_continuous_active(chain);
    if (directional && pca_ready) {
      directional = rng.uniform() < (sparse ? 0.4 : 0.8);
    } else if (directional && simplex) {
      directional = rng.uniform() < (sparse ? 0.1 : 0.4);
    }
    if (directional && pca_ready) {
      const auto& st = pca_states[chain];
      std::vector<int> axes_ord(pca_dof);
      std::iota(axes_ord.begin(), axes_ord.end(), 0);
      for (int i = pca_dof - 1; i > 0; --i) {
        std::swap(axes_ord[i], axes_ord[static_cast<int>(rng.uniform() * (i + 1))]);
      }
      for (int col : axes_ord) {
        tangent_dir_to_step(st.vecs, col, st.pwidths[col], d);
        line(x, d, lo, hi, chain, rng, {}, nullptr, 0, active_grid);
      }
    } else if (directional) {
      int n = 0;
      for (auto const& e : entries) {
        if (e.active(chain)) n += std::max(1, static_cast<int>(e.node->length()) - 1);
      }
      std::vector<Vec> frame;
      for (int i = 0; i < n; ++i) {
        Vec v(dimension);
        for (auto const& e : entries) if (e.active(chain)) {
          const int size = static_cast<int>(e.node->length());
          if (size == 1) { v[e.start] = rng.normal(); continue; }
          for (int k = 1; k < size; ++k) {
            double q = rng.normal() / std::sqrt(static_cast<double>(k) * (k + 1));
            for (int j = 0; j < k; ++j) v[e.start + j] += q;
            v[e.start + k] -= k * q;
          }
        }
        for (auto const& q : frame) {
          double dot = std::inner_product(q.begin(), q.end(), v.begin(), 0.0);
          for (int j = 0; j < dimension; ++j) v[j] -= dot * q[j];
        }
        double norm = std::sqrt(std::inner_product(v.begin(), v.end(), v.begin(), 0.0));
        if (!(norm > 0.0)) throw std::runtime_error("Singular block direction");
        for (double& value : v) value /= norm;
        frame.push_back(std::move(v));
      }
      if (rng.uniform() < 0.5) std::reverse(frame.begin(), frame.end());
      for (auto const& axis : frame) {
        for (auto const& e : entries) {
          const int j = e.start, size = static_cast<int>(e.node->length());
          const double w = widths[chain][j];
          if (size == 1) { d[j] = w * axis[j]; continue; }
          double sum = 0.0;
          for (int k = 0; k < size - 1; ++k) { d[j + k] = w * axis[j + k]; sum += d[j + k]; }
          d[j + size - 1] = -sum;
        }
        line(x, d, lo, hi, chain, rng, {}, nullptr, 0, active_grid);
      }
    }
    for (int i : order) {
      auto const& e = entries[i];
      const int j = e.start, size = static_cast<int>(e.node->length());
      if (do_joint_bg && i == joint_gate_idx) continue;
      if (do_joint_bg && i == branch_idx) {
        joint_branch_gate(x, entries[static_cast<std::size_t>(branch_idx)],
                          entries[static_cast<std::size_t>(joint_gate_idx)],
                          chain, rng, active_grid);
        continue;
      }
      if (e.levels) { finite(x, e, chain, rng, report, active_grid); continue; }
      if (!e.active(chain)) {
        const bool invariant = e.inactive_likelihood_invariant;
        const double start = invariant ? 0.0 : eval_likelihood(main_plan, chain, active_grid);
        e.node->randomSample(&rng, chain);
        Vec next = x;
        std::copy_n(e.node->value(chain), size, next.begin() + j);
        view->setValue(next, chain);
        if (invariant || std::log(rng.uniform()) < eval_likelihood(main_plan, chain, active_grid) - start) x.swap(next);
        else view->setValue(x, chain);
        ++report.redraws;
        continue;
      }
      if (directional) continue;
      if (size > 1 && sparse && rng.uniform() < 0.5) {
        const double start = eval_likelihood(main_plan, chain, active_grid);
        e.node->randomSample(&rng, chain);
        Vec next = x;
        std::copy_n(e.node->value(chain), size, next.begin() + j);
        view->setValue(next, chain);
        const double change = eval_likelihood(main_plan, chain, active_grid) - start;
        if (std::isnan(change)) throw std::runtime_error("Undefined simplex proposal ratio");
        if (std::log(rng.uniform()) < change) x.swap(next); else view->setValue(x, chain);
        continue;
      }
      if (size == 1) {
        std::fill(d.begin(), d.end(), 0.0);
        d[j] = widths[chain][j];
        if (e.role == SamplerRole::kSlope && e.shift != 0.0 && intercept_idx >= 0 &&
            entries[static_cast<std::size_t>(intercept_idx)].active(chain)) {
          d[entries[static_cast<std::size_t>(intercept_idx)].start] = -e.shift * d[j];
          line(x, d, lo, hi, chain, rng, {}, nullptr, j, active_grid);
        } else {
          const ViewPlan* single = local_plans[i].view ? &local_plans[i] : nullptr;
          line(x, d, lo, hi, chain, rng, {}, single, j, active_grid);
        }
      } else {
        const int pivot = static_cast<int>(rng.uniform() * size);
        const bool forward = rng.uniform() < 0.5;
        for (int h = 1; h < size; ++h) {
          const int k = (pivot + (forward ? h : size - h)) % size;
          std::fill(d.begin(), d.end(), 0.0);
          d[j + pivot] = widths[chain][j + pivot];
          d[j + k] = -d[j + pivot];
          line(x, d, lo, hi, chain, rng, {}, nullptr, 0, active_grid);
        }
      }
    }
  }

  // See `Kernel::rescale()` for the prior factors along the scale orbit.
  static double scalar_prior_log_density(const StochasticNode* node, double val, unsigned int chain) {
    const auto* dist = dynamic_cast<const jags::ScalarDist*>(node->distribution());
    if (!dist) return -inf;
    const unsigned long npar = dist->npar();
    std::vector<const double*> pars(npar);
    for (unsigned long i = 0; i < npar; ++i) pars[i] = node->parents()[i]->value(chain);
    return dist->logDensity(val, jags::PDF_PRIOR, pars, node->lowerLimit(chain), node->upperLimit(chain));
  }

  // See `Kernel::shift_intercept()` and `Kernel::rescale()` for the required prior.
  static bool is_std_normal_innovation(const ResolvedEntry& e) {
    return e.role == SamplerRole::kInnovation && e.node->length() == 1 && !jags::isBounded(e.node) &&
           e.node->distribution()->name() == "dnorm" && e.node->parents().size() >= 2 &&
           e.node->parents()[0]->isFixed() && e.node->parents()[1]->isFixed() &&
           e.node->parents()[0]->value(0)[0] == 0.0 && e.node->parents()[1]->value(0)[0] == 1.0;
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Paired correction for an additional Metropolis move
  //'
  //' Test a shift or change of scale outside the corrected sweep.
  //'
  //' @section Model and estimand of the extra move:
  //' For target \eqn{p(x)L(x)} compare a proposed `y` with `x`. Let
  //' \eqn{T} be the surrogate likelihood and \eqn{D} the paired log
  //' correction of `eval_likelihood()`. The proposal here is either prior
  //' reversible or a symmetric auxiliary step with a change of variables.
  //'
  //' @section Derivation:
  //' 1. Save `before` and the child parents. Set the graph to `y` and
  //'    evaluate `after` with one new direction coin. The log likelihood
  //'    contribution is \eqn{\log T(y)-\log T(x)+D}. The surrogate terms
  //'    cancel, leaving the full likelihood and auxiliary density ratios.
  //' 2. For a prior-reversible step the prior cancels the reverse proposal
  //'    ratio. Otherwise add the log prior difference and `jacobian` of the
  //'    transformation paired with its inverse in `Kernel::rescale()`.
  //' 3. Accept with probability \eqn{\min(1,\exp(\mathrm{change}))}.
  //'    Restore `x` on rejection. No exact log density has been cached.
  //'
  //' @section What must not change:
  //' This proposal did not run a surrogate sweep. Omitting `after` minus
  //' `before` would therefore remove part of its likelihood ratio.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `RoBMA/tests/testthat/test-selection-exchange.R`
  //' * `maths/checks/sampler-maps.py`
  //' @noRd
  void exchange_move(Vec& x, Vec& y, unsigned int chain, RNG& rng,
                     bool prior = false, double jacobian = 0.0) {
    ExchangeStep step;
    auto trial = grid;
    const double before = eval_likelihood(main_plan, chain, &trial, &step);
    if (!std::isfinite(before)) return;
    const double lp = prior ? view->logPrior(chain) : 0.0;
    view->setValue(y, chain);
    step.finish(rng);
    const double after = eval_likelihood(main_plan, chain, &trial, &step);
    const double change = (after - before) + step.correction + jacobian +
                          (prior ? view->logPrior(chain) - lp : 0.0);
    if (std::isfinite(change) && (change >= 0.0 || std::log(rng.uniform()) < change)) x.swap(y);
    else view->setValue(x, chain);
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Likelihood check for a prior-reversible move
  //'
  //' Correct a proposed translation or rescaling of the current group.
  //'
  //' @section Model and estimand of the likelihood-only ratio:
  //' For prior \eqn{p} and likelihood \eqn{L}, assume
  //' \eqn{p(x)q(x,dy)=p(y)q(y,dx)} in the current conditional graph.
  //'
  //' @section Derivation:
  //' 1. Multiply both proposal flows by the corresponding likelihood.
  //'    Their ratio is \eqn{L(y)/L(x)}. Use `Kernel::exchange_move()` for
  //'    paired auxiliary proposals and invalidate `known_lp`.
  //' 2. Otherwise compute the log likelihood difference, subtracting the
  //'    current log prior from any known full conditional. Cache the full
  //'    score of the accepted state or restore the original state.
  //'
  //' @section What must not change:
  //' Prior reversibility alone does not establish equality of likelihoods.
  //' Retain the check even on a working predictor ridge.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `RoBMA/tests/testthat/test-selection-exchange.R`
  //' * `maths/checks/sampler-maps.py`
  //' @noRd
  void likelihood_move(Vec& x, Vec& y, unsigned int chain, RNG& rng,
                       bool& have_lp, double& known_lp) {
    if (group_spec.exchange && !reports[chain]->fallback && main_plan.any_hook) {
      exchange_move(x, y, chain, rng);
      have_lp = false;
      return;
    }
    const double ll_before = have_lp ? (known_lp - view->logPrior(chain)) : view->logLikelihood(chain);
    if (!std::isfinite(ll_before)) return;
    view->setValue(y, chain);
    const double ll_after = view->logLikelihood(chain);
    const double delta = ll_after - ll_before;
    if (std::isfinite(delta) && (delta >= 0.0 || std::log(rng.uniform()) < delta)) {
      x.swap(y);
      have_lp = true;
      known_lp = ll_after + view->logPrior(chain);
    } else {
      view->setValue(x, chain);
      have_lp = true;
      known_lp = ll_before + view->logPrior(chain);
    }
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Moving the intercept and innovations together
  //'
  //' Propose a translation for a scalar loading and normal intercept.
  //'
  //' @section Model and estimand of the intercept shift:
  //' Condition on positive `lambda` \eqn{\lambda} and other parameters.
  //' The active intercept has prior \eqn{\mu\sim N(m_0,1/p_0)} and the
  //' \eqn{K} innovations \eqn{z_i} are independent standard normals.
  //' Keep \eqn{\mu+\lambda z_i} fixed during the proposal.
  //'
  //' @section Derivation:
  //' 1. Use coordinates \eqn{(\mu,z_i+\mu/\lambda)}. This shear has unit
  //'    determinant. A displacement \eqn{s} gives
  //'    \eqn{\mu'=\mu+s,\ z'_i=z_i-s/\lambda}, reversed by \eqn{-s}.
  //' 2. Expand the prior quadratic along the line. The conditional precision
  //'    `post_prec` and mean `post_mean` of the displacement are
  //' \deqn{P=p_0+K/\lambda^2,\qquad m=\{p_0(m_0-\mu)+\sum_i z_i/\lambda\}/P.}
  //' 3. Draw `s` from \eqn{N(m,1/P)}. This conditional prior draw is prior
  //'    reversible. Apply `Kernel::likelihood_move()` for the actual graph.
  //'
  //' @section What must not change:
  //' The scalar loading must stay fixed. Do not apply this conditional to
  //' bounded intercepts or innovations with a different prior.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `RoBMA/tests/testthat/test-selection-exchange.R`
  //' * `maths/checks/sampler-maps.py`
  //' @noRd
  void shift_intercept(Vec& x, unsigned int chain, RNG& rng, bool& have_lp, double& known_lp) {
    const ResolvedEntry* intercept = nullptr;
    const WorkingChartData* wc = nullptr;
    std::vector<int> inn_idx;
    for (const auto& e : entries) {
      if (e.role == SamplerRole::kIntercept) {
        if (intercept) return;
        intercept = &e;
      } else if (e.role == SamplerRole::kInnovation) {
        if (!is_std_normal_innovation(e)) return;
        inn_idx.push_back(e.start);
      }
      if (!wc && e.working && e.working->loading_ref.len == 1) wc = e.working.get();
    }
    if (!intercept || !wc || inn_idx.empty() || !intercept->active(chain) ||
        intercept->node->length() != 1 || jags::isBounded(intercept->node) ||
        intercept->node->distribution()->name() != "dnorm" || intercept->node->parents().size() < 2) {
      return;
    }
    const double lambda = wc->loading_ref.read_scalar(chain);
    if (!std::isfinite(lambda) || !(lambda > 1e-12)) return;
    const double m0 = intercept->node->parents()[0]->value(chain)[0];
    const double prec0 = intercept->node->parents()[1]->value(chain)[0];
    if (!std::isfinite(m0) || !std::isfinite(prec0) || !(prec0 > 0.0)) return;
    const double mu = x[intercept->start];
    double sum_z = 0.0;
    for (int id : inn_idx) sum_z += x[id];
    const double inv_lam = 1.0 / lambda;
    const double post_prec = prec0 + static_cast<double>(inn_idx.size()) * inv_lam * inv_lam;
    if (!std::isfinite(post_prec) || !(post_prec > 0.0)) return;
    const double post_mean = (prec0 * (m0 - mu) + sum_z * inv_lam) / post_prec;
    const double s = post_mean + rng.normal() / std::sqrt(post_prec);
    if (!std::isfinite(s) || s == 0.0) return;
    Vec y = x;
    y[intercept->start] = mu + s;
    for (int id : inn_idx) y[id] = x[id] - s * inv_lam;
    likelihood_move(x, y, chain, rng, have_lp, known_lp);
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Scale and innovation moves
  //'
  //' Move along a scale orbit, then check the full likelihood.
  //'
  //' @section Model and estimand of the scale transformation:
  //' Let `a` be the positive scale and \eqn{z} the `K` innovations. In
  //' a split model `ws` \eqn{w} is `rho` or its complement. For the prior
  //' slice, require independent scale and share priors conditional on the
  //' other nodes and standard normal innovations. Preserve the posterior,
  //' including the density in the original scale and share coordinates.
  //'
  //' @section Derivation:
  //' 1. With `c` \eqn{=e^u}, set \eqn{z'=z/c}. Without a split set
  //'    \eqn{a'=ac}. With a split hold \eqn{a^2(1-w)} fixed and multiply
  //'    \eqn{a^2 w} by \eqn{c^2}. Thus
  //' \deqn{d=1-w+wc^2,\qquad a'=a\sqrt d,\qquad w'=wc^2/d.}
  //' 2. Invert with \eqn{-u}. The unsplit determinant is \eqn{c^{1-K}}.
  //'    With a split the scale and share determinant is
  //'    \eqn{\sqrt d\,c^2/d^2}. Complementing the share twice leaves the
  //'    absolute value unchanged. Multiplying by \eqn{c^{-K}} gives
  //' \deqn{\log J=(2-K)u-3\log a'+3\log a.}
  //' 3. `log_f` adds the scalar log priors, \eqn{-\|z\|^2/(2c^2)}
  //'    and `jac`, dropping the constant \eqn{3\log a}. Slice in `u` by
  //'    randomized stepping out and shrinkage as in `Kernel::line()`. The
  //'    group law makes translation of the origin add only a constant to
  //'    the log density. Apply `Kernel::likelihood_move()`.
  //' 4. For undeclared sharing, an inactive share or nonstandard innovations,
  //'    use a symmetric normal `t` with the unsplit transformation. Accept
  //'    with the full log posterior difference plus \eqn{(1-K)t}, using
  //'    `Kernel::exchange_move()` for a paired likelihood.
  //'
  //' @section What must not change:
  //' Apply the share floor to both endpoints of this extra move only.
  //' It must not bound the model or the ordinary slice. Retain the prior
  //' ratio for the symmetric step even when the likelihood is constant.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `RoBMA/tests/testthat/test-selection-exchange.R`
  //' * `maths/checks/sampler-maps.py`
  //' @noRd
  void rescale(Vec& x, unsigned int chain, RNG& rng, bool& have_lp, double& known_lp) {
    const ResolvedEntry* scale_entry = nullptr;
    const ResolvedEntry* rho_entry = nullptr;
    std::vector<int> inn_idx;
    for (const auto& e : entries) {
      if (e.role == SamplerRole::kSpread) {
        if (scale_entry) return;
        scale_entry = &e;
      } else if (e.role == SamplerRole::kParameter && group_spec.scale_share_mode > 0) {
        if (rho_entry) return;
        rho_entry = &e;
      } else if (e.role == SamplerRole::kInnovation) {
        inn_idx.push_back(e.start);
      }
    }
    if (!scale_entry || inn_idx.empty() || !scale_entry->active(chain)) return;
    const int scale_idx = scale_entry->start;
    const double a = x[scale_idx];
    if (!(a > 0.0) || !std::isfinite(a)) return;
    double a_lo = 0.0, a_hi = 0.0;
    scale_entry->node->support(&a_lo, &a_hi, 1, chain);
    if (!(a > a_lo && a < a_hi)) return;

    const int mode = group_spec.scale_share_mode;
    const bool all_std_norm = std::all_of(entries.begin(), entries.end(), [](const ResolvedEntry& e) {
      return e.role != SamplerRole::kInnovation || is_std_normal_innovation(e);
    });
    if (mode < 0 || !all_std_norm || (mode > 0 && (!rho_entry || !rho_entry->active(chain)))) {
      // Fallback: generic 1-parameter (tau, z) MH move when share mode is undeclared.
      const double t = 0.4 * rng.normal() / std::sqrt(static_cast<double>(dimension));
      Vec y = x;
      y[scale_idx] *= std::exp(t);
      if (!(y[scale_idx] > a_lo && y[scale_idx] < a_hi)) return;
      for (int id : inn_idx) y[id] *= std::exp(-t);
      if (group_spec.exchange && !reports[chain]->fallback && main_plan.any_hook) {
        exchange_move(x, y, chain, rng, true, (1.0 - static_cast<double>(inn_idx.size())) * t);
        have_lp = false;
        return;
      }
      const double lp = have_lp ? known_lp : view->logFullConditional(chain);
      view->setValue(y, chain);
      const double lp_after = view->logFullConditional(chain);
      const double ratio = lp_after - lp + (1.0 - static_cast<double>(inn_idx.size())) * t;
      if (std::isnan(ratio)) throw std::runtime_error("Invalid random-scale move");
      if (std::log(rng.uniform()) < ratio) {
        x.swap(y);
        have_lp = true;
        known_lp = lp_after;
      } else {
        view->setValue(x, chain);
        have_lp = true;
        known_lp = lp;
      }
      return;
    }

    constexpr double kWeightFloor = 9.5367431640625e-7;  // 2^-20
    const int K = static_cast<int>(inn_idx.size());
    double z2 = 0.0;
    for (int id : inn_idx) z2 += x[id] * x[id];
    double r_lo = 0.0, r_hi = 1.0, ws = 1.0, wrest = 0.0;
    int rho_idx = -1;
    if (mode > 0) {
      rho_idx = rho_entry->start;
      const double rho = x[rho_idx];
      rho_entry->node->support(&r_lo, &r_hi, 1, chain);
      if (!(rho > r_lo && rho < r_hi)) return;
      ws = (mode == 1) ? rho : (1.0 - rho);
      wrest = (mode == 1) ? (1.0 - rho) : rho;
      if (!(ws >= kWeightFloor && ws <= 1.0 - kWeightFloor)) return;
    }

    auto transform = [&](double u, double& a_new, double& rho_new, double& c_out) -> bool {
      const double c = std::exp(u);
      const double c2 = std::exp(2.0 * u);
      if (!(c > 0.0) || !std::isfinite(c) || !(c2 > 0.0) || !std::isfinite(c2)) return false;
      c_out = c;
      if (mode == 0) {
        a_new = a * c;
        rho_new = 0.0;
        return std::isfinite(a_new) && a_new > a_lo && a_new < a_hi;
      }
      const double d = wrest + ws * c2;
      if (!(d > 0.0) || !std::isfinite(d)) return false;
      a_new = a * std::sqrt(d);
      const double ws_new = (ws * c2) / d;
      rho_new = (mode == 1) ? ws_new : (wrest / d);
      return std::isfinite(a_new) && a_new > a_lo && a_new < a_hi &&
             std::isfinite(rho_new) && rho_new > r_lo && rho_new < r_hi &&
             ws_new >= kWeightFloor && ws_new <= 1.0 - kWeightFloor;
    };

    auto log_f = [&](double u) -> double {
      double a_new = 0.0, rho_new = 0.0, c = 1.0;
      if (!transform(u, a_new, rho_new, c)) return -inf;
      double lp = scalar_prior_log_density(scale_entry->node, a_new, chain);
      if (mode > 0) lp += scalar_prior_log_density(rho_entry->node, rho_new, chain);
      const double zterm = -0.5 * z2 / (c * c);
      const double jac = (mode == 0)
          ? (1.0 - static_cast<double>(K)) * u
          : (2.0 - static_cast<double>(K)) * u - 3.0 * std::log(a_new);
      const double val = lp + zterm + jac;
      return std::isfinite(val) ? val : -inf;
    };

    const double f0 = log_f(0.0);
    if (!std::isfinite(f0)) return;
    const double logy = f0 - rng.exponential();
    double u_lo = -0.5 * rng.uniform();
    double u_hi = u_lo + 0.5;
    int s_lo = static_cast<int>(std::floor(40.0 * rng.uniform()));
    int s_hi = 39 - s_lo;
    while (s_lo > 0 && log_f(u_lo) > logy) { u_lo -= 0.5; --s_lo; }
    while (s_hi > 0 && log_f(u_hi) > logy) { u_hi += 0.5; --s_hi; }
    double u_sel = 0.0;
    for (int iter = 0; iter < 256; ++iter) {
      if (!(u_hi > u_lo)) return;
      const double u_try = u_lo + (u_hi - u_lo) * rng.uniform();
      if (log_f(u_try) >= logy) { u_sel = u_try; break; }
      if (u_try < 0.0) u_lo = u_try;
      else u_hi = u_try;
    }
    if (u_sel == 0.0) return;
    double a_new = 0.0, rho_new = 0.0, c = 1.0;
    if (!transform(u_sel, a_new, rho_new, c)) return;
    Vec y = x;
    y[scale_idx] = a_new;
    if (mode > 0) y[rho_idx] = rho_new;
    for (int id : inn_idx) y[id] = x[id] / c;
    likelihood_move(x, y, chain, rng, have_lp, known_lp);
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Likelihood correction for a variance budget
  //'
  //' Apply `orbit_proposal()` at the current gate pattern.
  //'
  //' @section Model and estimand of the budget move:
  //' Given the gates, the root fraction has a Beta prior and amounts have
  //' independent unit-rate Gamma priors. The posterior also includes every
  //' child likelihood, even those reading individual amounts.
  //'
  //' @section Derivation:
  //' 1. Pass `open` and `alpha` in graph order to `orbit_proposal()`.
  //'    Its transformation and reverse step balance under the joint prior.
  //' 2. The remaining Metropolis ratio is \eqn{L(y)/L(x)}. Restore `x` on
  //'    rejection. Count successful proposals and acceptances after adaptation.
  //'
  //' @section What must not change:
  //' An unchanged active variance does not imply an unchanged graph density.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-orbit.R`
  //' @noRd
  void orbit(Vec& x, unsigned int chain, RNG& rng, Record& report) {
    if (!entries.front().orbit.is_root) throw std::runtime_error("Invalid orbit root declaration");
    std::vector<int> open;
    Vec alpha;
    for (int j = 1; j < dimension; ++j) {
      if (entries[j].orbit.is_root || !(entries[j].orbit.alpha > 0.0)) {
        throw std::runtime_error("Invalid orbit amount declaration");
      }
      const double flag = entries[j].gate ? entries[j].gate->value(chain)[0] : 1.0;
      if (flag != 0.0 && flag != 1.0) throw std::runtime_error("Invalid budget gate");
      open.push_back(static_cast<int>(flag));
      alpha.push_back(entries[j].orbit.alpha);
    }
    Vec proposal = x;
    if (!orbit_proposal(proposal, open, entries.front().orbit.a, entries.front().orbit.b, alpha, rng)) return;
    const double initial = view->logLikelihood(chain);
    view->setValue(proposal, chain);
    const double change = view->logLikelihood(chain) - initial;
    if (std::isnan(change)) throw std::runtime_error("Invalid budget likelihood ratio");
    const bool keep = std::log(rng.uniform()) < change;
    if (keep) x.swap(proposal); else view->setValue(x, chain);
    if (!adapt) { ++report.proposed; report.accepted += keep; }
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Elliptical slice for Gaussian innovations
  //'
  //' Draw a common angle for all entries of the group.
  //'
  //' @section Model and estimand of the innovation block:
  //' For independent standard normal coordinates `x` the conditional target
  //' is \eqn{\phi_I(x)T(x)} for likelihood `eval_likelihood()`. Augment
  //' with independent `nu` \eqn{\sim N(0,I)} and a uniform height under
  //' \eqn{T(x)}.
  //'
  //' @section Derivation:
  //' 1. Set `log_y` to the log likelihood minus a unit exponential. Propose
  //'    `prop` \eqn{=x\cos\theta+\nu\sin\theta}. Completing the rotation
  //'    with \eqn{\nu'=\nu\cos\theta-x\sin\theta} preserves both the normal
  //'    product and volume. The reverse angle is \eqn{-\theta}.
  //' 2. Start with a uniform angle and a full-circle bracket containing zero.
  //'    On rejection shrink the side away from zero. The same rejected
  //'    angles bracket the old and accepted points in the reverse path,
  //'    with the same uniform densities.
  //' 3. Accept when the log likelihood exceeds `log_y`. If a surrogate was
  //'    used the endpoint correction in `Kernel::update()` still applies.
  //'
  //' @section What must not change:
  //' Use the likelihood alone in the height test. The rotation already
  //' accounts for the entire joint innovation prior.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `tests/testthat/test-generic-samplers.R`
  //' * `RoBMA/tests/testthat/test-mv-fastpaths.R`
  //' @noRd
  void elliptical(Vec& x, unsigned int chain, RNG& rng, bt_proposal_grid_v1* active_grid = nullptr) {
    constexpr double kTwoPi = 6.283185307179586476925286766559;
    Vec nu(dimension), prop(dimension);
    for (int j = 0; j < dimension; ++j) nu[j] = rng.normal();
    const double ll_cur = eval_likelihood(main_plan, chain, active_grid);
    if (!std::isfinite(ll_cur)) throw std::runtime_error("Nonfinite initial elliptical log likelihood");
    const double log_y = ll_cur - rng.exponential();
    double theta = kTwoPi * rng.uniform();
    double theta_min = theta - kTwoPi;
    double theta_max = theta;
    for (int iter = 0; iter < 2048; ++iter) {
      const double ct = std::cos(theta);
      const double st = std::sin(theta);
      for (int j = 0; j < dimension; ++j) prop[j] = x[j] * ct + nu[j] * st;
      view->setValue(prop, chain);
      const double ll_prop = eval_likelihood(main_plan, chain, active_grid);
      if (std::isnan(ll_prop)) {
        view->setValue(x, chain);
        throw std::runtime_error("Undefined elliptical log likelihood");
      }
      if (ll_prop >= log_y) {
        x.swap(prop);
        return;
      }
      if (theta < 0.0) theta_min = theta;
      else theta_max = theta;
      if (!(theta_max > theta_min)) {
        view->setValue(x, chain);
        return;
      }
      theta = theta_min + (theta_max - theta_min) * rng.uniform();
    }
    view->setValue(x, chain);
    throw std::runtime_error("Elliptical slice could not resolve the conditional support");
  }

  // MODEL AND ESTIMAND: ask the maintainer before changing them.
  // Record the decision in BayesToolsVerse (.agents/decisions/).
  //' Full-target correction of a surrogate sweep
  //'
  //' Dispatch one group update and record corrections made to its proposal.
  //'
  //' @section Model and estimand of the corrected transition:
  //' Given all other graph nodes, the posterior is
  //' \eqn{\pi(x)\propto p(x)L(x)}. Assume a reversible proposal kernel
  //' \eqn{q} for \eqn{\tilde\pi(x)\propto p(x)T(x)} with the same prior
  //' and a deterministic surrogate likelihood positive on the target support.
  //'
  //' @section Derivation:
  //' 1. Dispatch `Kernel::gaussian()` directly. Otherwise use `Kernel::sweep()`
  //'    or `Kernel::elliptical()`, enabling the grid only for a corrected
  //'    group with a hook and no fallback. Without a surrogate no extra
  //'    likelihood test is needed.
  //' 2. Proposal reversibility gives \eqn{q(y,dx)/q(x,dy)=\tilde\pi(x)/\tilde\pi(y)}
  //'    in the ratio of flows. Subtract the coarse log change from the full
  //'    log change to get
  //' \deqn{\mathrm{change}=\log\frac{L(y)T(x)}{L(x)T(y)}.}
  //'    Only the endpoint usage flags matter. A screened finite self-move
  //'    can defer and skip the full evaluation.
  //' 3. For exchange use `eval_likelihood()` at the two endpoints. With
  //'    forward auxiliary law \eqn{f} and paired reverse law \eqn{g}, add
  //'    \eqn{\log(g/f)} to the preceding expression. `step.correction`
  //'    already contains the entire result. Accept when log uniform is
  //'    below `change`, otherwise restore the graph and `x`.
  //' 4. Apply any separate shift, scale or budget move to the resulting
  //'    state. Outside adaptation count each sweep correction once, including
  //'    one simulated attempt if any child drew auxiliaries or reached its cap.
  //' 5. During adaptation learn widths and optional axes. After 50 ordinary
  //'    correction attempts compare the accepted fraction raised to
  //'    \eqn{1/d} with `threshold`, using at most four directions and one for
  //'    elliptical slices. A low rate selects full updates. Freeze this choice
  //'    and the widths and axes before retained sampling.
  //'
  //' @section What must not change:
  //' Do not add prior or transport terms a second time. Count attempted
  //' simulation separately from ordinary warm-up and never treat an
  //' auxiliary log ratio as a cached full conditional.
  //'
  //' @section Decisions:
  //' None recorded
  //'
  //' @section Checks:
  //' * `RoBMA/tests/testthat/test-selection-exchange.R`
  //' * `RoBMA/tests/testthat/test-corrected-sampler.R`
  //' * `maths/checks/sampler-maps.py`
  //' @noRd
  void update(unsigned int chain, RNG* rng) override {
    Vec x(dimension);
    view->getValue(x, chain);
    auto& report = *reports[chain];
    if (method == SamplerMethod::kGaussian) { gaussian(x, chain, *rng); return; }
    Vec before = x;
    bool screen = corrected && !report.fallback && main_plan.any_hook;
    if (screen && !entries.front().active_levels.empty() &&
        std::all_of(entries.begin(), entries.end(), [&](const ResolvedEntry& e) { return !e.active(chain); })) {
      screen = false;
    }
    ExchangeStep step;
    const bool exchange = screen && group_spec.exchange;
    const bool defer_exact_start = screen && !exchange && (method == SamplerMethod::kScreen);
    const double start = (screen && !exchange && !defer_exact_start) ? view->logFullConditional(chain) : 0.0;
    double coarseStart = 0.0, coarseEnd = 0.0;
    bt_proposal_grid_v1 trial = grid;
    trial.used_surrogate = 0;
    bt_proposal_grid_v1* active_grid = screen ? &trial : nullptr;
    if (exchange) {
      coarseStart = eval_likelihood(main_plan, chain, active_grid, &step);
      if (!std::isfinite(coarseStart)) return;
    } else if (screen) coarseStart = eval_full_conditional(main_plan, chain, active_grid);
    const int32_t entering = trial.used_surrogate;
    if (method == SamplerMethod::kElliptical) {
      elliptical(x, chain, *rng, active_grid);
    } else {
      sweep(x, chain, *rng, report, active_grid);
    }
    // The correction concerns the endpoints only. Evaluating a third
    // level during enumeration is not evidence about this proposal.
    trial.used_surrogate = entering;
    bool have_exact_lp = false;
    double current_exact_lp = 0.0;
    const bool screen_unchanged = (method == SamplerMethod::kScreen && x == before);
    if (screen && !screen_unchanged) {
      if (exchange) {
        step.finish(*rng);
        coarseEnd = eval_likelihood(main_plan, chain, active_grid, &step);
        if (!std::isfinite(coarseEnd)) { view->setValue(before, chain); return; }
      } else coarseEnd = eval_full_conditional(main_plan, chain, active_grid);
    }
    if (trial.used_surrogate != 0 && !screen_unchanged) {
      const double end_exact = exchange ? 0.0 : view->logFullConditional(chain);
      double start_exact = start;
      if (defer_exact_start) {
        view->setValue(before, chain);
        start_exact = view->logFullConditional(chain);
      }
      const double change = exchange ? step.correction : (end_exact - start_exact) - (coarseEnd - coarseStart);
      if (std::isnan(change)) throw std::runtime_error("Invalid selection correction ratio");
      const bool keep = std::log(rng->uniform()) < change;
      if (keep) {
        if (defer_exact_start) view->setValue(x, chain);
        have_exact_lp = !exchange;
        current_exact_lp = end_exact;
      } else {
        if (!defer_exact_start) view->setValue(before, chain);
        x = before;
        have_exact_lp = !exchange;
        current_exact_lp = start_exact;
      }
      // A low auxiliary acceptance rate is not a reason to force expensive
      // exact integration on every subsequent evaluation of the surrogate.
      if (adapt) {
        if (!step.simulated) { ++report.warm; report.warmAccepted += keep; }
      } else {
        ++report.proposed;
        report.accepted += keep;
        // Count one correction even when several children used auxiliary
        // draws, or when an attempt limit led back to integration.
        if (step.simulated) {
          ++report.simulated;
          report.simulatedAccepted += keep;
        }
      }
    } else {
      if (screen && !exchange && !defer_exact_start && x == before) {
        have_exact_lp = true;
        current_exact_lp = start;
      }
      ++report.exact;
    }
    if (method == SamplerMethod::kLocation || method == SamplerMethod::kCluster) {
      shift_intercept(x, chain, *rng, have_exact_lp, current_exact_lp);
    }
    if (method == SamplerMethod::kScale ||
        ((method == SamplerMethod::kLocation || method == SamplerMethod::kCluster) &&
         group_spec.scale_share_mode >= 0)) {
      rescale(x, chain, *rng, have_exact_lp, current_exact_lp);
    }
    if (method == SamplerMethod::kOrbit) orbit(x, chain, *rng, report);
    if (adapt) {
      const int iteration = ++steps[chain];
      if (method != SamplerMethod::kElliptical && iteration <= 5000) for (int j = 0; j < dimension; ++j) {
        double& w = widths[chain][j];
        const double target = std::abs(x[j] - before[j]) * 3.0;
        if (target > 0.0 && std::isfinite(target)) w += (target - w) / std::min(100, iteration + 5);
      }
      if (use_pca && iteration <= 5000 && all_continuous_active(chain)) {
        auto& st = pca_states[chain];
        Vec u(pca_dof, 0.0);
        state_to_tangent(x, u);
        bool finite_u = true;
        for (double v : u) if (!std::isfinite(v)) { finite_u = false; break; }
        if (finite_u) {
          ++st.n;
          const double inv_k = 1.0 / static_cast<double>(st.n);
          Vec delta(pca_dof), delta2(pca_dof);
          for (int r = 0; r < pca_dof; ++r) {
            delta[r] = u[r] - st.mean[r];
            st.mean[r] += delta[r] * inv_k;
            delta2[r] = u[r] - st.mean[r];
          }
          for (int r = 0; r < pca_dof; ++r) {
            for (int c = 0; c <= r; ++c) {
              const double inc = delta[r] * delta2[c];
              st.m2[r * pca_dof + c] += inc;
              if (c != r) st.m2[c * pca_dof + r] += inc;
            }
          }
          if (st.n == 100 || st.n == 250 || st.n == 500 || (st.n > 500 && st.n % 500 == 0)) {
            fit_pca(st);
          }
        }
      }
      if (report.warm == 50) {
        const double rate = static_cast<double>(report.warmAccepted) / 50.0;
        const int eff_dim = (method == SamplerMethod::kElliptical) ? 1 : std::min(report.dimension, 4);
        const double eff = (eff_dim <= 1) ? rate : std::pow(rate, 1.0 / eff_dim);
        if (eff < threshold) report.fallback = true;
      }
    }
  }
};

void validate_entry_support(const ResolvedEntry& e, SamplerMethod method) {
  if (method == SamplerMethod::kElliptical) {
    if (e.node->length() != 1 || e.levels > 0 || jags::isBounded(e.node) ||
        e.node->distribution()->name() != "dnorm" || e.node->parents().size() < 2 ||
        !e.node->parents()[0]->isFixed() || !e.node->parents()[1]->isFixed() ||
        e.node->parents()[0]->value(0)[0] != 0.0 || e.node->parents()[1]->value(0)[0] != 1.0) {
      throw std::runtime_error("EllipticalSlice requires unbounded i.i.d. dnorm(0, 1) scalar nodes");
    }
    return;
  }
  if (method == SamplerMethod::kReduced &&
      (e.node->distribution()->name() == "dbtlatent" || e.node->distribution()->name() == "dbtnormals")) return;
  if ((method == SamplerMethod::kOrbit || method == SamplerMethod::kReduced) && e.node->length() != 1) {
    throw std::runtime_error("A variance budget requires scalar coordinates");
  }
  if ((e.levels > 0) != e.node->isDiscreteValued() ||
      (e.node->length() > 1 && e.node->distribution()->name() != "ddirch")) {
    throw std::runtime_error("The declared sampling coordinate has the wrong support");
  }
  if (e.levels > 0) {
    if (e.node->length() != 1) {
      throw std::runtime_error("A finite discrete sampler requires a scalar node");
    }
    double lo = 0.0, hi = 0.0;
    e.node->support(&lo, &hi, 1, 0);
    const double expected_lo = (e.role == SamplerRole::kBranch) ? 1.0 : 0.0;
    const double expected_hi = expected_lo + static_cast<double>(e.levels - 1);
    if (!std::isfinite(lo) || !std::isfinite(hi) || lo != expected_lo || hi != expected_hi) {
      throw std::runtime_error("Declared finite sampler levels do not match node support");
    }
  }
}

void validate_group_in_graph(const ResolvedGroup& grp, const jags::Graph& graph) {
  if (grp.gaussian) {
    grp.gaussian->prec_ref.validate_informative(graph);
    if (!grp.gaussian->loading_ref.empty()) grp.gaussian->loading_ref.validate_informative(graph);
    if (!grp.gaussian->offset_ref.empty()) grp.gaussian->offset_ref.validate_informative(graph);
  }
  for (const auto& e : grp.entries) {
    if (e.gate && !e.gate->isFixed() && !graph.contains(const_cast<jags::Node*>(e.gate))) {
      throw std::runtime_error("Sampler gate node is not in the informative JAGS graph");
    }
    if (!e.active_levels.empty() && e.gate) {
      if (const auto* sgate = dynamic_cast<const jags::StochasticNode*>(e.gate)) {
        double glo = 0.0, ghi = 0.0;
        sgate->support(&glo, &ghi, 1, 0);
        if (std::isfinite(glo) && std::isfinite(ghi)) {
          for (int lvl : e.active_levels) {
            if (static_cast<double>(lvl) < glo || static_cast<double>(lvl) > ghi) {
              throw std::runtime_error("Declared sampler active level is outside gate support");
            }
          }
        }
      }
    }
    validate_entry_support(e, grp.method);
    if (e.working && e.working->kind != WorkingChartKind::kNone) {
      if (grp.method != SamplerMethod::kLocation &&
          grp.method != SamplerMethod::kCluster &&
          grp.method != SamplerMethod::kBias) {
        throw std::runtime_error("Unsupported Gaussian gate working chart");
      }
      const auto& wc = *e.working;
      if (wc.pred_mode == PredictorMode::kNode) {
        wc.predictor_ref.validate_informative(graph);
      } else {
        for (const auto& term : wc.fixed_design_terms) {
          if (!term.is_fixed) term.node.validate_informative(graph);
        }
      }
      if (!wc.prec_ref.empty()) wc.prec_ref.validate_informative(graph);
      if (!wc.spread_ref.empty()) wc.spread_ref.validate_informative(graph);
      if (!wc.loading_ref.empty()) wc.loading_ref.validate_informative(graph);
      for (const auto& b : wc.cov_blocks) b.validate_informative(graph);
    }
  }
}

}  // namespace

ScopedPlanFactory::ScopedPlanFactory(ResolvedPlan plan,
                                     std::shared_ptr<std::vector<RecordPtr>> collector,
                                     unsigned int nchain)
    : plan_(std::move(plan)), collector_(std::move(collector)), nchain_(nchain) {
  for (const auto& g : plan_.groups) {
    if (!g.prior_only) has_informative_groups_ = true;
  }
  jags::Model::samplerFactories().push_front(this);
  installed_ = true;
}

ScopedPlanFactory::~ScopedPlanFactory() {
  if (installed_) {
    jags::Model::samplerFactories().remove(this);
    installed_ = false;
  }
}

std::vector<jags::Sampler*> ScopedPlanFactory::makeSamplers(
    std::list<StochasticNode*> const& nodes,
    jags::Graph const& graph) const {
  auto* self = const_cast<ScopedPlanFactory*>(this);
  if (self->consumed_ || !has_informative_groups_) return {};

  std::unordered_set<const StochasticNode*> available(nodes.begin(), nodes.end());
  for (const auto& grp : self->plan_.groups) {
    if (grp.prior_only) continue;
    for (const auto& e : grp.entries) {
      if (!available.count(e.node)) {
        throw std::runtime_error("Declared sampler target was not available in the JAGS sampling graph");
      }
    }
    validate_group_in_graph(grp, graph);
  }

  std::vector<std::unique_ptr<jags::Sampler>> built;
  built.reserve(self->plan_.groups.size());
  for (auto& grp : self->plan_.groups) {
    if (grp.prior_only) continue;
    std::sort(grp.entries.begin(), grp.entries.end(),
              [](const ResolvedEntry& a, const ResolvedEntry& b) { return a.id() < b.id(); });
    std::vector<StochasticNode*> block;
    block.reserve(grp.entries.size());
    for (const auto& e : grp.entries) block.push_back(e.node);
    if (grp.method == SamplerMethod::kComponents) {
      built.emplace_back(make_component_sampler(grp, graph, nchain_, collector_));
      continue;
    }
    if (grp.method == SamplerMethod::kReduced) {
      // The latent variables of a likelihood depend on its shape.
      const bool multilevel = grp.reduced->shape >= 0;
      built.emplace_back(make_reduced_sampler(new GraphView(block, graph, multilevel), std::move(grp), graph, collector_));
      continue;
    }
    std::vector<StochasticNode*> spreads;
    for (const auto& e : grp.entries) if (e.role == SamplerRole::kSpread) spreads.push_back(e.node);
    built.emplace_back(new Kernel(group_view(block, spreads, graph), std::move(grp), graph, collector_));
  }
  if (plan_.effects) built.back().reset(follow_with_effect_moves(std::move(built.back()), *plan_.effects, graph));
  if (plan_.jumps) built.back().reset(follow_with_mode_jumps(std::move(built.back()), *plan_.jumps, graph));
  if (plan_.average) built.back().reset(follow_with_gaussian_average(std::move(built.back()), *plan_.average, graph));
  if (plan_.joint_gates) {
    if (built.empty()) throw std::runtime_error("Joint gates need a sampler in the data graph");
    built.back() = std::make_unique<JointGates>(std::move(built.back()), *plan_.joint_gates, graph, nchain_);
  }
  self->consumed_ = true;
  std::vector<jags::Sampler*> out;
  out.reserve(built.size());
  for (auto& s : built) out.push_back(s.release());
  return out;
}

void ScopedPlanFactory::emit_prior_only_records() {
  for (const auto& grp : plan_.groups) {
    if (!grp.prior_only || grp.entries.empty()) continue;
    int directions = 0;
    for (const auto& e : grp.entries) {
      validate_entry_support(e, grp.method);
      directions += std::max(1, static_cast<int>(e.node->length()) - 1);
    }
    if (!collector_) continue;
    for (unsigned int c = 0; c < nchain_; ++c) {
      auto rec = std::make_shared<Record>(grp.entries.front().id(), grp.method,
                                          static_cast<int>(c), directions);
      rec->prior_only = true;
      if (grp.method == SamplerMethod::kReadout) {
        if (grp.prior_probs.empty() || static_cast<int>(grp.prior_probs.size()) != grp.entries.front().levels) {
          throw std::runtime_error("Prior-only FiniteReadout requires declared prior probabilities");
        }
        double psum = 0.0;
        for (double p : grp.prior_probs) {
          if (!std::isfinite(p) || p < 0.0) {
            throw std::runtime_error("Prior-only FiniteReadout requires valid nonnegative prior probabilities");
          }
          psum += p;
        }
        if (std::abs(psum - 1.0) > 1e-6) {
          throw std::runtime_error("Prior-only FiniteReadout prior probabilities must sum to one");
        }
        rec->levels = grp.entries.front().levels;
        rec->prior_probs = grp.prior_probs;
      }
      collector_->push_back(std::move(rec));
    }
  }
}

void ScopedPlanFactory::verify_complete() const {
  if (has_informative_groups_ && !consumed_) {
    throw std::runtime_error("Declared sampler plan was not consumed during JAGS initialization");
  }
}

}  // namespace bt
