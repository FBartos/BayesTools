// Stage B2 sampler runtime: lifecycle-scoped ScopedPlanFactory, explicit
// bt_proposal_hook_v2 surrogate evaluators, and run-local Record collection.
// Zero dbtplan graph markers and zero thread_local side-channels.
#include <graph/Graph.h>
#include <graph/StochasticNode.h>
#include <model/Model.h>
#include <module/Module.h>
#include <rng/RNG.h>
#include <sampler/GraphView.h>
#include <sampler/Sampler.h>
#include <sampler/SamplerFactory.h>

#include <BayesTools_api.h>
#include "bt_proposal_hook_registry.h"
#include "bt_sampler_runtime.h"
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
        std::lock_guard<std::mutex> lock(entry->call_mtx);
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

double eval_likelihood(const ViewPlan& plan, unsigned int chain, bt_proposal_grid_v1* grid) {
  if (!grid || !plan.any_hook) {
    return plan.view->logLikelihood(chain);
  }
  double sum = 0.0;
  std::vector<const double*> parent_ptrs;
  std::vector<int64_t> parent_lens;
  for (const auto& cp : plan.children) {
    if (!cp.hook_entry) {
      sum += cp.child->logDensity(chain, jags::PDF_LIKELIHOOD);
      continue;
    }
    std::unique_lock<std::mutex> hlock(cp.hook_entry->call_mtx);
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
    parent_ptrs.resize(n_p);
    parent_lens.resize(n_p);
    for (std::size_t k = 0; k < n_p; ++k) {
      parent_ptrs[k] = parents[k]->value(chain);
      parent_lens[k] = static_cast<int64_t>(parents[k]->length());
    }
    double term = 0.0;
    bt_error_v1 err{};
    bt_error_init(&err);
    const bt_status_t st = cp.hook_entry->hook.evaluate_proposal(
        cp.hook_entry->hook.user_data,
        cp.child->value(chain),
        static_cast<int64_t>(cp.child->length()),
        parent_ptrs.data(),
        parent_lens.data(),
        static_cast<int32_t>(n_p),
        grid,
        &term,
        &err);
    hlock.unlock();
    if (st != BT_OK) {
      throw std::runtime_error(err.message[0] ? err.message : "Domain proposal hook evaluation failed");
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
};

struct Kernel final : jags::Sampler {
  GraphView* view;
  ResolvedGroup group_spec;
  std::vector<ResolvedEntry> entries;
  SamplerMethod method;
  int dimension;
  bool adapt = true;
  bool corrected = false;
  double threshold = 0.0;
  bt_proposal_grid_v1 grid{};
  std::vector<RecordPtr> reports;
  std::vector<Vec> widths;
  std::vector<int> steps;
  std::vector<GaussianJointWorkspace> workspaces;
  std::vector<ChainScratch> scratches;
  std::vector<std::unique_ptr<GraphView>> local;
  ViewPlan main_plan;
  std::vector<ViewPlan> local_plans;

  Kernel(GraphView* graph, ResolvedGroup grp, const jags::Graph& model,
         const std::shared_ptr<std::vector<RecordPtr>>& collector)
      : Sampler(graph), view(graph), group_spec(std::move(grp)), entries(std::move(group_spec.entries)) {
    method = group_spec.method;
    adapt = method != SamplerMethod::kReadout && method != SamplerMethod::kGaussian;
    corrected = group_spec.coarse;
    threshold = group_spec.min_acceptance;
    grid.struct_size = static_cast<uint32_t>(sizeof(bt_proposal_grid_v1));
    grid.mean_step = group_spec.grid_mean;
    grid.var_step = group_spec.grid_var;
    grid.log_weight_step = group_spec.grid_log_weight;
    grid.max_rules = static_cast<int32_t>(group_spec.max_rules);
    grid.used_surrogate = 0;

    dimension = 0;
    Vec width;
    main_plan = build_view_plan(view);
    local_plans.reserve(entries.size());
    for (auto& e : entries) {
      e.start = dimension;
      if (method != SamplerMethod::kGaussian && e.role == SamplerRole::kInnovation) {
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
    const bool needs_gauss_ws = (method == SamplerMethod::kGaussian ||
                                 method == SamplerMethod::kLocation ||
                                 method == SamplerMethod::kCluster ||
                                 method == SamplerMethod::kBias);
    for (unsigned int c = 0; c < nch; ++c) {
      widths.push_back(width);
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
    return method != SamplerMethod::kGaussian && method != SamplerMethod::kReadout;
  }
  void adaptOff() override { adapt = false; }
  bool checkAdaptation() const override { return true; }

  // Restricted line slice with randomized finite stepping-out and
  // shrinkage. Bracketing expands a uniformly split number of times.
  void line(Vec& x, const Vec& direction, const Vec& lower, const Vec& upper,
            unsigned int chain, RNG& rng, const std::function<double()>& collapsed = {},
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
      if (single && single->view) {
        single->view->setValue(&y[focal], 1, chain);
        return eval_full_conditional(*single, chain, active_grid);
      }
      view->setValue(y, chain);
      return collapsed ? collapsed() : eval_full_conditional(main_plan, chain, active_grid);
    };
    double current = collapsed
        ? collapsed()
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

    // Refresh owned buffers on every evaluation after any setValue().
    auto refresh_base = [&]() -> GaussianJointData {
      gp.prec_ref.read(chain, scratch.prec);
      if (scratch.prec.size() != gp.n) throw std::runtime_error("Mismatched Gaussian precision length");
      if (!gp.offset_ref.empty()) {
        gp.offset_ref.read(chain, scratch.offset);
        if (scratch.offset.size() != gp.n) throw std::runtime_error("Mismatched Gaussian offset length");
        for (std::size_t i = 0; i < gp.n; ++i) scratch.offset[i] += gp.fixed_offset[i];
      } else {
        scratch.offset = gp.fixed_offset;
      }
      if (clustered) {
        gp.loading_ref.read(chain, scratch.loading);
        if (scratch.loading.size() != gp.n) throw std::runtime_error("Mismatched Gaussian loading length");
      }
      return GaussianJointData{
          gp.n, gp.p, gp.m, gp.y.data(), gp.X.data(), scratch.prec.data(),
          scratch.offset.data(), gp.mean.data(), gp.sd.data(), gp.group.data()};
    };
    auto marginal = [&]() -> GaussianJointData {
      GaussianJointData d = refresh_base();
      return clustered ? workspace.clusters.integrate(d, scratch.loading.data()) : d;
    };

    for (int j = static_cast<int>(p + m); j < last; ++j) {
      auto& e = entries[j];
      auto collapsed = [&]() {
        return gaussian_collapsed(marginal(), gates.data(), workspace) + e.node->logDensity(chain, jags::PDF_FULL);
      };
      if (e.role == SamplerRole::kIndicator) {
        x[j] = 0.0; view->setValue(x, chain);
        double off = collapsed();
        x[j] = 1.0; view->setValue(x, chain);
        double on = collapsed();
        if (!std::isfinite(off - on)) throw std::runtime_error("Unresolved Gaussian scale odds");
        if (rng.uniform() >= 1.0 / (1.0 + std::exp(off - on))) { x[j] = 0.0; view->setValue(x, chain); }
      } else if (e.role == SamplerRole::kSpread) {
        if (!e.active(chain)) {
          e.node->randomSample(&rng, chain);
          x[j] = e.node->value(chain)[0]; view->setValue(x, chain);
        } else {
          Vec d(dimension), lo(dimension), hi(dimension);
          e.node->support(&lo[j], &hi[j], 1, chain);
          d[j] = widths[chain][j];
          line(x, d, lo, hi, chain, rng, collapsed);
        }
      } else {
        throw std::runtime_error("Unexpected Gaussian scale coordinate");
      }
    }
    gaussian_joint_update(marginal(), gp.inclusion.data(), gates.data(), x.data(), rng, workspace);
    if (clustered) {
      GaussianJointData base = refresh_base();
      workspace.clusters.restore(base, scratch.loading.data(), gates.data(), x.data(), x.data() + last, rng);
    }
    for (std::size_t j = 0; j < m; ++j) x[j + p] = static_cast<double>(gates[j]);
    view->setValue(x, chain);
  }

  // At a branch switch translate the active intercept to keep the
  // average bias-adjusted predictor constant. The change of variables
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

      GaussianJointData data{
          n, p, 0, wc.y.data(), wc.X.data(), nullptr, scratch.offset.data(),
          mean.data(), sd.data(), group.data()};
      std::vector<int> innovations;
      const bool is_cluster_chart = (wc.kind == WorkingChartKind::kClusterPrec ||
                                     wc.kind == WorkingChartKind::kClusterBlock1x1);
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
        wc.loading_ref.read(chain, scratch.loading);
        data.precision = scratch.prec.data();
      } else if (wc.kind == WorkingChartKind::kClusterBlock1x1) {
        scratch.prec.resize(n);
        for (std::size_t h = 0; h < n; ++h) {
          const double v11 = wc.cov_blocks[h].read_scalar(chain);
          scratch.prec[h] = wc.weight[h] / v11;
        }
        wc.loading_ref.read(chain, scratch.loading);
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
      } else {
        throw std::runtime_error("Unknown working chart kind");
      }

      if (is_cluster_chart) {
        for (const auto& e : entries) {
          if (e.role == SamplerRole::kInnovation) innovations.push_back(e.start);
        }
        w.clusters.initialize(wc.membership.data(), n, innovations.size());
        for (std::size_t i = 0; i < n; ++i) {
          scratch.offset[i] -= scratch.loading[i] * x[innovations[w.clusters.owner[i]]];
        }
        data = w.clusters.integrate(data, scratch.loading.data());
      }

      gaussian_detail::prepare(data, w);
      gaussian_detail::condition(data, w, w.current);
      auto& fit = w.current;
      Vec z(p);
      if (x[j] == 0.0) {
        for (std::size_t col = 0; col < p; ++col) z[col] = (x[index[col]] - mean[col]) / sd[col];
        gaussian_detail::solve_transpose(fit, z);
        for (std::size_t col = 0; col < p; ++col) {
          moves.push_back({index[col], x[index[col]], mean[col] + w.scale[col] * (fit.mode[col] + z[col])});
        }
      } else {
        for (std::size_t col = 0; col < p; ++col) z[col] = (x[index[col]] - mean[col]) / w.scale[col] - fit.mode[col];
        for (std::size_t col = 0; col < p; ++col) {
          double prior = 0.0;
          for (std::size_t h = col; h < p; ++h) prior += fit.lower[h * p + col] * z[h];
          moves.push_back({index[col], mean[col] + sd[col] * prior, x[index[col]]});
        }
      }
      for (std::size_t col = 0; col < p; ++col) jacobian -= w.log_scale[col] + std::log(fit.lower[col * p + col]);
      if (!innovations.empty()) {
        Vec shift_vec(innovations.size(), 0.0);
        for (std::size_t i = 0; i < n; ++i) {
          double delta = 0.0;
          for (std::size_t col = 0; col < p; ++col) delta += wc.X[i + col * n] * moves[col].open;
          shift_vec[w.clusters.owner[i]] -= scratch.loading[i] * scratch.prec[i] * delta;
        }
        for (std::size_t col = 0; col < innovations.size(); ++col) {
          const int id = innovations[col];
          const double change = shift_vec[col] / w.clusters.information[col];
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

  void sweep(Vec& x, unsigned int chain, RNG& rng, Record& report,
             bt_proposal_grid_v1* active_grid = nullptr) {
    Vec lo(dimension), hi(dimension), d(dimension);
    std::vector<int> order(entries.size());
    std::iota(order.begin(), order.end(), 0);
    if (rng.uniform() < 0.5) std::reverse(order.begin(), order.end());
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
    if (directional && simplex) directional = rng.uniform() < (sparse ? 0.1 : 0.4);
    if (directional) {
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
        const ViewPlan* single = local_plans[i].view ? &local_plans[i] : nullptr;
        line(x, d, lo, hi, chain, rng, {}, single, j, active_grid);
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

  void rescale(Vec& x, unsigned int chain, RNG& rng) {
    if (!(x[0] > 0.0)) return;
    const double t = 0.4 * rng.normal() / std::sqrt(static_cast<double>(dimension));
    Vec y = x;
    y[0] *= std::exp(t);
    double l = 0.0, u = 0.0;
    entries[0].node->support(&l, &u, 1, chain);
    if (!(y[0] > l && y[0] < u)) return;
    int innovations = 0;
    for (const auto& e : entries) if (e.role == SamplerRole::kInnovation) {
      y[e.start] *= std::exp(-t);
      ++innovations;
    }
    const double lp = view->logFullConditional(chain);
    view->setValue(y, chain);
    const double ratio = view->logFullConditional(chain) - lp + (1.0 - innovations) * t;
    if (std::isnan(ratio)) throw std::runtime_error("Invalid random-scale move");
    if (std::log(rng.uniform()) < ratio) x.swap(y); else view->setValue(x, chain);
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
    const double start = screen ? view->logFullConditional(chain) : 0.0;
    double coarseStart = 0.0, coarseEnd = 0.0;
    bt_proposal_grid_v1 trial = grid;
    trial.used_surrogate = 0;
    bt_proposal_grid_v1* active_grid = screen ? &trial : nullptr;
    if (screen) coarseStart = eval_full_conditional(main_plan, chain, active_grid);
    const int32_t entering = trial.used_surrogate;
    sweep(x, chain, *rng, report, active_grid);
    // The correction concerns the endpoints only. Evaluating a third
    // level during enumeration is not evidence about this proposal.
    trial.used_surrogate = entering;
    if (screen) coarseEnd = eval_full_conditional(main_plan, chain, active_grid);
    if (trial.used_surrogate != 0 && (method != SamplerMethod::kScreen || x != before)) {
      const double change = (view->logFullConditional(chain) - start) - (coarseEnd - coarseStart);
      if (std::isnan(change)) throw std::runtime_error("Invalid selection correction ratio");
      const bool keep = std::log(rng->uniform()) < change;
      if (!keep) { view->setValue(before, chain); x = before; }
      if (adapt) { ++report.warm; report.warmAccepted += keep; }
      else { ++report.proposed; report.accepted += keep; }
    } else {
      ++report.exact;
    }
    if (method == SamplerMethod::kScale) rescale(x, chain, *rng);
    if (method == SamplerMethod::kOrbit) orbit(x, chain, *rng, report);
    if (adapt) {
      const int iteration = ++steps[chain];
      if (iteration <= 5000) for (int j = 0; j < dimension; ++j) {
        double& w = widths[chain][j];
        const double target = std::abs(x[j] - before[j]) * 3.0;
        if (target > 0.0 && std::isfinite(target)) w += (target - w) / std::min(100, iteration + 5);
      }
      if (report.warm == 50 &&
          std::pow(static_cast<double>(report.warmAccepted) / 50.0, 1.0 / report.dimension) < threshold) {
        report.fallback = true;
      }
    }
  }
};

void validate_entry_support(const ResolvedEntry& e, SamplerMethod method) {
  if (method == SamplerMethod::kOrbit && e.node->length() != 1) {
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

// Empty JAGS module preserved so rjags::load.module("BayesTools", ...) remains
// a clean no-op for any downstream caller. Exposes zero distributions/factories.
class BayesToolsModule final : public jags::Module {
public:
  BayesToolsModule() : jags::Module("BayesTools") {}
  ~BayesToolsModule() override { unload(); }
};
static BayesToolsModule bt_jags_module;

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
    built.emplace_back(new Kernel(new GraphView(block, graph), std::move(grp), graph, collector_));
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
