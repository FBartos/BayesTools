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
#include "gaussian_joint.h"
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

// Capture the hooked children only at the two ends of a reversible sweep.
// The domain owns the auxiliary distribution, the chain owns all random draws.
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

  void finish(RNG& chain_rng) {
    rng = &chain_rng;
    reverse = rng->uniform() < 0.5;
  }
};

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
      record->exchange = group_spec.exchange;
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

  // Restricted line slice with randomized finite stepping-out and
  // shrinkage. Bracketing expands a uniformly split number of times.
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

  // The graph must give the observations the density that the declared
  // variances, slope and design give them.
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

  // At a branch switch translate the active intercept to keep the
  // average bias-adjusted predictor constant. The change of variables
  struct BranchFit {
    bool ok = false;
    Vec mode, lower, scale;
    double log_jac = 0.0;
    // Cluster-chart cached terms for exact innovation centering:
    bool has_cluster = false;
    Vec y_pre, X_pre, prec_pre, load_pre, info;
  };

  // has unit Jacobian. Sample in this coordinate by exact enumeration.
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

  // Condition the working Gaussian chart for a given non-slab, non-innovation
  // offset vector. Writes into `w` and `scratch` and populates `out`.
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

  // Exact reversible partition-Gibbs update over (branch x gate) with
  // per-branch Gaussian slab transports (and exact cluster-mean tracking).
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

  static double scalar_prior_log_density(const StochasticNode* node, double val, unsigned int chain) {
    const auto* dist = dynamic_cast<const jags::ScalarDist*>(node->distribution());
    if (!dist) return -inf;
    const unsigned long npar = dist->npar();
    std::vector<const double*> pars(npar);
    for (unsigned long i = 0; i < npar; ++i) pars[i] = node->parents()[i]->value(chain);
    return dist->logDensity(val, jags::PDF_PRIOR, pars, node->lowerLimit(chain), node->upperLimit(chain));
  }

  static bool is_std_normal_innovation(const ResolvedEntry& e) {
    return e.role == SamplerRole::kInnovation && e.node->length() == 1 && !jags::isBounded(e.node) &&
           e.node->distribution()->name() == "dnorm" && e.node->parents().size() >= 2 &&
           e.node->parents()[0]->isFixed() && e.node->parents()[1]->isFixed() &&
           e.node->parents()[0]->value(0)[0] == 0.0 && e.node->parents()[1]->value(0)[0] == 1.0;
  }

  // Plain Metropolis moves outside the sweep still need the same likelihood
  // ratio, with the original prior and Jacobian where the proposal needs them.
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

  // Exact centered (mu_intercept, z_1..z_K) translation move along the constant
  // predictor ridge mu' = mu + s, z_c' = z_c - s / lambda (unit Jacobian).
  // Draws s from its exact prior conditional and verifies with an exact MH
  // likelihood check (accepting at ~100% when mu + lambda * z_c is invariant).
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

  // Exact scale-group interweaving move along the likelihood-invariant orbit
  // (tau_between -> e^u tau_between, z -> e^-u z, holding tau_within constant
  // when rho is present). Samples u via a 1D prior-only slice step (zero
  // likelihood evaluations) followed by an exact MH likelihood check.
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

  // Exact elliptical slice sampler (Murray, Adams & MacKay 2010) for
  // coupled i.i.d. N(0, 1) latent innovation blocks. Zero tuning parameters;
  // updates all G coordinates simultaneously in O(1) likelihood evaluations.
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
