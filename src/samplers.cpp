// Model-local sampling declarations. Only a graph containing a plan
// observation can activate this factory. The observation has unit mass.
#include <distribution/VectorDist.h>
#include <graph/Graph.h>
#include <graph/StochasticNode.h>
#include <sampler/GraphView.h>
#include <sampler/Sampler.h>
#include <sampler/SamplerFactory.h>
#include <module/Module.h>
#include <rng/RNG.h>

#include <BayesTools_api.h>
#include "bt_sampler_codec.h"
#include "gaussian_joint.h"
#include "orbit.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace bt {
using Vec = std::vector<double>;
using Lengths = std::vector<unsigned long>;
using Params = std::vector<const double*>;
using jags::StochasticNode;
using jags::GraphView;
using jags::RNG;
constexpr double inf = std::numeric_limits<double>::infinity();

struct Marker final : jags::VectorDist {
  Marker() : VectorDist("dbtplan", 8) {}
  bool isSupportFixed(std::vector<bool> const&) const override { return true; }
  bool checkParameterLength(const Lengths& len) const override {
    return len.size() == 8 && len[0] > 0 && len[1] == 1 && len[2] > 0 &&
           len[3] >= kSamplerHeaderLen && len[3] <= kSamplerHeaderLen + kSamplerMaxNamespaceLen &&
           len[4] > 0 && len[6] > 0 && len[4] == len[7] && len[5] % len[4] == 0;
  }
  bool checkParameterValue(const Params& p, const Lengths& len) const override {
    if (len[2] == 1 && p[2][0] == -1.0) {
      // Always active sentinel.
    } else {
      for (unsigned long i = 0; i < len[2]; ++i) {
        if (!is_exact_int_in(p[2][i], 0, 10000000)) return false;
      }
    }
    SamplerSpecV1 spec;
    return decode_sampler_spec(p[3], static_cast<std::size_t>(len[3]), spec);
  }
  unsigned long length(const Lengths&) const override { return 1; }
  double logDensity(const double* x, jags::PDFType, const Params&, const Lengths&) const override {
    return x[0] == 1.0 ? 0.0 : -inf;
  }
  void randomSample(double* x, const Params&, const Lengths&, RNG*) const override { x[0] = 1.0; }
  void support(double* l, double* u, const Params&, const Lengths&) const override { *l = 1.0; *u = 1.0; }
};

struct Entry {
  StochasticNode* node;
  StochasticNode* tag;
  SamplerSpecV1 spec;
  int start = 0;

  int id() const noexcept { return spec.site_id; }
  SamplerRole role() const noexcept { return spec.role; }
  int levels() const noexcept { return spec.levels; }
  bool active(double value) const {
    auto* levels_node = tag->parents()[2];
    const double* p = levels_node->value(0);
    return p[0] == -1.0 || std::find(p, p + levels_node->length(), value) != p + levels_node->length();
  }
  bool active(unsigned int chain) const { return active(*tag->parents()[1]->value(chain)); }
};

// Only the sampler that owns this record writes to it. History is collected
// separately from restorable caches and never participates in proposals.
struct Record {
  int id;
  SamplerMethod method;
  int chain, dimension;
  int warm = 0, warmAccepted = 0, proposed = 0, accepted = 0, redraws = 0, exact = 0;
  bool fallback = false;
  int levels = 0;
  Vec probability;
  Record(const Entry& e, SamplerMethod m, int c, int d)
      : id(e.id()), method(m), chain(c + 1), dimension(d) {}
};
using RecordPtr = std::shared_ptr<Record>;
static thread_local std::vector<RecordPtr> records;
static thread_local bool capture = false;

bool lookup_proposal_hook(const std::string& dist_name, bt_proposal_hook_v2& out);

struct ChildPlan {
  StochasticNode* child = nullptr;
  bool has_hook = false;
  bt_proposal_hook_v2 hook{};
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
    bt_proposal_hook_v2 hook{};
    if (child && child->distribution() && lookup_proposal_hook(child->distribution()->name(), hook)) {
      if (!jags::isObserved(child) || !child->isFixed() ||
          child->lowerBound() != nullptr || child->upperBound() != nullptr) {
        throw std::runtime_error("Proposal hook requires a fully observed unbounded stochastic child");
      }
      const auto n_parents = static_cast<int32_t>(child->parents().size());
      if (hook.expected_n_parents > 0 && n_parents != hook.expected_n_parents) {
        throw std::runtime_error("Proposal hook parent arity mismatch");
      }
      cp.has_hook = true;
      cp.hook = hook;
      plan.any_hook = true;
    }
    plan.children.push_back(cp);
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
    if (!cp.has_hook) {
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
    const bt_status_t st = cp.hook.evaluate_proposal(
        cp.hook.user_data,
        cp.child->value(chain),
        static_cast<int64_t>(cp.child->length()),
        parent_ptrs.data(),
        parent_lens.data(),
        static_cast<int32_t>(n_p),
        grid,
        &term,
        &err);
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

struct Kernel final : jags::Sampler {
  GraphView* view;
  std::vector<Entry> entries;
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
  std::vector<std::unique_ptr<GraphView>> local;
  ViewPlan main_plan;
  std::vector<ViewPlan> local_plans;

  Kernel(GraphView* graph, std::vector<Entry> fields, const jags::Graph& model)
      : Sampler(graph), view(graph), entries(std::move(fields)) {
    const auto& head = entries.front().spec;
    method = head.method;
    adapt = method != SamplerMethod::kReadout && method != SamplerMethod::kGaussian;
    corrected = head.coarse();
    threshold = head.min_acceptance;
    grid.struct_size = static_cast<uint32_t>(sizeof(bt_proposal_grid_v1));
    grid.mean_step = head.grid_mean;
    grid.var_step = head.grid_var;
    grid.log_weight_step = head.grid_log_weight;
    grid.max_rules = static_cast<int32_t>(head.max_rules);
    grid.used_surrogate = 0;

    dimension = 0;
    Vec width;
    main_plan = build_view_plan(view);
    local_plans.reserve(entries.size());
    for (auto& e : entries) {
      e.start = dimension;
      if (method != SamplerMethod::kGaussian && e.role() == SamplerRole::kInnovation) {
        local.emplace_back(new GraphView(std::vector<StochasticNode*>{e.node}, model));
        local_plans.push_back(build_view_plan(local.back().get()));
      } else {
        local.emplace_back();
        local_plans.emplace_back();
      }
      for (unsigned long k = 0; k < e.node->length(); ++k) width.push_back(e.spec.scale);
      dimension += static_cast<int>(e.node->length());
    }
    for (unsigned int c = 0; c < jags::nchain(view); ++c) {
      widths.push_back(width);
      if (method == SamplerMethod::kGaussian || method == SamplerMethod::kLocation ||
          method == SamplerMethod::kCluster || method == SamplerMethod::kBias) {
        workspaces.emplace_back();
      }
      steps.push_back(0);
      int directions = 0;
      for (auto const& e : entries) directions += std::max(1, static_cast<int>(e.node->length()) - 1);
      auto record = std::make_shared<Record>(entries.front(), method, static_cast<int>(c), directions);
      reports.push_back(record);
      if (capture) records.push_back(record);
    }
  }

  std::string name() const override {
    return entries.front().spec.qualified_method_name();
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
    auto& workspace = workspaces.at(chain);
    auto& parents = entries.front().tag->parents();
    const std::uint64_t n_obs = static_cast<std::uint64_t>(parents[4]->length());
    const std::uint64_t x_len = static_cast<std::uint64_t>(parents[5]->length());
    if (n_obs == 0 || x_len % n_obs != 0) throw std::runtime_error("Invalid Gaussian design");
    const std::uint64_t p_u64 = x_len / n_obs;
    if (p_u64 < 1 || p_u64 > static_cast<std::uint64_t>(entries.size()) ||
        dimension != static_cast<int>(entries.size())) {
      throw std::runtime_error("Invalid Gaussian coefficient layout");
    }
    const int p = static_cast<int>(p_u64);
    int m = 0;
    std::vector<int> group(p);
    Vec mean(p), sd(p);
    for (int j = 0; j < p; ++j) {
      const auto& sp = entries[j].spec;
      if (sp.tag != PayloadTag::kGaussianCoef) {
        throw std::runtime_error("Invalid Gaussian coefficient declaration");
      }
      mean[j] = sp.payload[0];
      sd[j] = sp.payload[1];
      group[j] = static_cast<int>(sp.payload[2]);
      if (group[j] < 0 || group[j] > dimension - p || !(sd[j] > 0.0)) {
        throw std::runtime_error("Invalid Gaussian group");
      }
      m = std::max(m, group[j]);
    }
    if (p + m > dimension) throw std::runtime_error("Invalid Gaussian indicator layout");
    std::vector<int> gates(m);
    Vec prob(m);
    for (int j = 0; j < m; ++j) {
      const auto& sp = entries[j + p].spec;
      if (sp.tag != PayloadTag::kGaussianGate) {
        throw std::runtime_error("Invalid Gaussian indicator declaration");
      }
      prob[j] = sp.payload[0];
      gates[j] = static_cast<int>(x[j + p]);
    }
    GaussianJointData data{
        static_cast<std::size_t>(n_obs), static_cast<std::size_t>(p), static_cast<std::size_t>(m),
        parents[4]->value(chain), parents[5]->value(chain), parents[6]->value(chain),
        parents[7]->value(chain), mean.data(), sd.data(), group.data()};
    int last = dimension;
    while (last > p + m && entries[last - 1].role() == SamplerRole::kInnovation) --last;
    const bool clustered = last < dimension;
    if (static_cast<std::uint64_t>(parents[6]->length()) != n_obs * (clustered ? 3ULL : 1ULL)) {
      throw std::runtime_error("Mismatched Gaussian cluster declaration");
    }
    const double* loading = data.precision + data.n;
    if (clustered) workspace.clusters.initialize(loading + data.n, data.n, static_cast<std::size_t>(dimension - last));
    auto marginal = [&]() {
      return clustered ? workspace.clusters.integrate(data, loading) : data;
    };
    for (int j = p + m; j < last; ++j) {
      auto& e = entries[j];
      auto collapsed = [&]() {
        return gaussian_collapsed(marginal(), gates.data(), workspace) + e.node->logDensity(chain, jags::PDF_FULL);
      };
      if (e.role() == SamplerRole::kIndicator) {
        x[j] = 0.0; view->setValue(x, chain);
        double off = collapsed();
        x[j] = 1.0; view->setValue(x, chain);
        double on = collapsed();
        if (!std::isfinite(off - on)) throw std::runtime_error("Unresolved Gaussian scale odds");
        if (rng.uniform() >= 1.0 / (1.0 + std::exp(off - on))) { x[j] = 0.0; view->setValue(x, chain); }
      } else if (e.role() == SamplerRole::kSpread) {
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
    gaussian_joint_update(marginal(), prob.data(), gates.data(), x.data(), rng, workspace);
    if (clustered) workspace.clusters.restore(data, loading, gates.data(), x.data(), x.data() + last, rng);
    for (int j = 0; j < m; ++j) x[j + p] = static_cast<double>(gates[j]);
    view->setValue(x, chain);
  }

  // At a branch switch translate the active intercept to keep the
  // average bias-adjusted predictor constant. The change of variables
  // has unit Jacobian. Sample in this coordinate by exact enumeration.
  void finite(Vec& x, const Entry& indicator, unsigned int chain, RNG& rng, Record& report,
              bt_proposal_grid_v1* active_grid = nullptr) {
    const int first = indicator.role() == SamplerRole::kBranch ? 1 : 0;
    const int k = indicator.levels(), j = indicator.start;
    const Entry* intercept = nullptr;
    auto shift = [&](double branch) {
      double result = 0.0;
      for (auto const& e : entries) {
        if (e.role() == SamplerRole::kSlope && e.active(branch)) result += x[e.start] * e.spec.shift;
      }
      return result;
    };
    if (first == 1 && method != SamplerMethod::kReadout) {
      for (auto const& e : entries) {
        if (e.role() == SamplerRole::kIntercept && e.active(chain) && !jags::isBounded(e.node) &&
            e.node->distribution()->name() == "dnorm") {
          intercept = &e;
        }
      }
    }
    const double center = intercept ? x[intercept->start] + shift(x[j]) : 0.0;
    struct Transport { int i; double closed, open; };
    std::vector<Transport> moves;
    double jacobian = 0.0;
    if (!first && indicator.spec.has_working_chart() && rng.uniform() < 0.8) {
      auto& parents = indicator.tag->parents();
      const std::uint64_t n_u64 = static_cast<std::uint64_t>(parents[4]->length());
      const std::uint64_t x_len = static_cast<std::uint64_t>(parents[5]->length());
      if (n_u64 == 0 || x_len % n_u64 != 0) throw std::runtime_error("Invalid working design");
      const int n = static_cast<int>(n_u64);
      const int p = static_cast<int>(x_len / n_u64);
      std::vector<int> index(p, -1), group(p, 0);
      Vec mean(p), sd(p), offset(parents[7]->value(chain), parents[7]->value(chain) + n);
      const double* X = parents[5]->value(chain);
      for (const auto& e : entries) {
        if (e.spec.tag != PayloadTag::kTransportCoef || e.tag->parents()[1] != indicator.node) continue;
        const int col = static_cast<int>(e.spec.payload[2]) - 1;
        if (col < 0 || col >= p || index[col] != -1 || !(e.spec.payload[1] > 0.0)) {
          throw std::runtime_error("Invalid slab coordinate");
        }
        index[col] = e.start;
        mean[col] = e.spec.payload[0];
        sd[col] = e.spec.payload[1];
        if (x[j] == 1.0) {
          for (int h = 0; h < n; ++h) offset[h] -= X[h + static_cast<std::size_t>(col) * n] * x[e.start];
        }
      }
      if (std::find(index.begin(), index.end(), -1) != index.end()) {
        throw std::runtime_error("Missing slab coordinate");
      }
      GaussianJointData data{
          static_cast<std::size_t>(n), static_cast<std::size_t>(p), 0, parents[4]->value(chain), X,
          parents[6]->value(chain), offset.data(), mean.data(), sd.data(), group.data()};
      auto& w = workspaces.at(chain);
      std::vector<int> innovations;
      const double* loading = data.precision + n;
      if (indicator.spec.tag == PayloadTag::kWorkingCluster) {
        for (const auto& e : entries) {
          if (e.role() == SamplerRole::kInnovation) innovations.push_back(e.start);
        }
        w.clusters.initialize(loading + n, static_cast<std::size_t>(n), innovations.size());
        for (int i = 0; i < n; ++i) offset[i] -= loading[i] * x[innovations[w.clusters.owner[i]]];
        data = w.clusters.integrate(data, loading);
      } else if (indicator.spec.tag == PayloadTag::kWorkingBlock) {
        w.whiten.apply(data, parents[6]->value(chain), static_cast<std::size_t>(parents[6]->length()));
      }
      gaussian_detail::prepare(data, w);
      gaussian_detail::condition(data, w, w.current);
      auto& fit = w.current;
      Vec z(p);
      if (x[j] == 0.0) {
        for (int col = 0; col < p; ++col) z[col] = (x[index[col]] - mean[col]) / sd[col];
        gaussian_detail::solve_transpose(fit, z);
        for (int col = 0; col < p; ++col) {
          moves.push_back({index[col], x[index[col]], mean[col] + w.scale[col] * (fit.mode[col] + z[col])});
        }
      } else {
        for (int col = 0; col < p; ++col) z[col] = (x[index[col]] - mean[col]) / w.scale[col] - fit.mode[col];
        for (int col = 0; col < p; ++col) {
          double prior = 0.0;
          for (int h = col; h < p; ++h) prior += fit.lower[h * p + col] * z[h];
          moves.push_back({index[col], mean[col] + sd[col] * prior, x[index[col]]});
        }
      }
      for (int col = 0; col < p; ++col) jacobian -= w.log_scale[col] + std::log(fit.lower[col * p + col]);
      if (!innovations.empty()) {
        Vec shift_vec(innovations.size());
        const double* precision = parents[6]->value(chain);
        for (int i = 0; i < n; ++i) {
          double delta = 0.0;
          for (int col = 0; col < p; ++col) delta += X[i + static_cast<std::size_t>(col) * n] * moves[col].open;
          shift_vec[w.clusters.owner[i]] -= loading[i] * precision[i] * delta;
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
      report.levels = k;
      for (double p : lp) report.probability.push_back(p / mass);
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
      if (e.levels()) continue;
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
      if (e.levels()) { finite(x, e, chain, rng, report, active_grid); continue; }
      if (!e.active(chain)) {
        // Only skip the likelihood ratio when the compiler explicitly marked
        // inactive draws as likelihood-invariant.
        const bool invariant = e.spec.inactive_likelihood_invariant();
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
    for (const auto& e : entries) if (e.role() == SamplerRole::kInnovation) {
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
    const auto& root = entries.front().spec;
    if (root.tag != PayloadTag::kOrbitRoot) throw std::runtime_error("Invalid orbit root declaration");
    std::vector<int> open;
    Vec alpha;
    for (int j = 1; j < dimension; ++j) {
      if (entries[j].spec.tag != PayloadTag::kOrbitAmount) {
        throw std::runtime_error("Invalid orbit amount declaration");
      }
      const double flag = entries[j].tag->parents()[1]->value(chain)[0];
      if (flag != 0.0 && flag != 1.0) throw std::runtime_error("Invalid budget gate");
      open.push_back(static_cast<int>(flag));
      alpha.push_back(entries[j].spec.payload[0]);
    }
    Vec proposal = x;
    if (!orbit_proposal(proposal, open, root.payload[0], root.payload[1], alpha, rng)) return;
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
    if (screen && entries.front().tag->parents()[2]->value(0)[0] != -1.0 &&
        std::all_of(entries.begin(), entries.end(), [&](const Entry& e) { return !e.active(chain); })) {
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

struct Factory final : jags::SamplerFactory {
  std::string name() const override { return "BayesTools::Declarations"; }
  std::vector<jags::Sampler*> makeSamplers(std::list<StochasticNode*> const& nodes,
                                           jags::Graph const& graph) const override {
    std::map<int, std::vector<Entry>> groups;
    for (auto* node : nodes) {
      for (auto* child : *node->stochasticChildren()) {
        if (!graph.contains(child) || !dynamic_cast<Marker const*>(child->distribution()) ||
            child->parents()[0] != node || !jags::isObserved(child)) continue;
        auto& p = child->parents();
        if (!p[2]->isFixed() || !p[3]->isFixed()) {
          throw std::runtime_error("Sampling declarations must be fixed");
        }
        SamplerSpecV1 spec;
        if (!decode_sampler_spec(p[3]->value(0), static_cast<std::size_t>(p[3]->length()), spec)) {
          throw std::runtime_error("Invalid sampler declaration");
        }
        const std::uint64_t len4 = static_cast<std::uint64_t>(p[4]->length());
        const std::uint64_t len6 = static_cast<std::uint64_t>(p[6]->length());
        if (spec.tag == PayloadTag::kWorkingCluster && 3ULL * len4 != len6) {
          throw std::runtime_error("Mismatched Gaussian cluster loadings");
        }
        if (spec.tag != PayloadTag::kWorkingBlock && spec.tag != PayloadTag::kWorkingCluster &&
            len4 != len6 && !(spec.method == SamplerMethod::kGaussian && 3ULL * len4 == len6)) {
          throw std::runtime_error("Mismatched Gaussian observation precisions");
        }
        if (spec.has_working_chart() &&
            (spec.levels != 2 ||
             (spec.method != SamplerMethod::kLocation &&
              spec.method != SamplerMethod::kCluster &&
              spec.method != SamplerMethod::kBias))) {
          throw std::runtime_error("Unsupported Gaussian gate working chart");
        }
        if (spec.method == SamplerMethod::kOrbit && node->length() != 1) {
          throw std::runtime_error("A variance budget requires scalar coordinates");
        }
        if ((spec.levels > 0) != node->isDiscreteValued() ||
            (node->length() > 1 && node->distribution()->name() != "ddirch")) {
          throw std::runtime_error("The declared sampling coordinate has the wrong support");
        }
        if (spec.levels > 0) {
          if (node->length() != 1) {
            throw std::runtime_error("A finite discrete sampler requires a scalar node");
          }
          double lo = 0.0, hi = 0.0;
          node->support(&lo, &hi, 1, 0);
          const double expected_lo = (spec.role == SamplerRole::kBranch) ? 1.0 : 0.0;
          const double expected_hi = expected_lo + static_cast<double>(spec.levels - 1);
          if (!std::isfinite(lo) || !std::isfinite(hi) || lo != expected_lo || hi != expected_hi) {
            throw std::runtime_error("Declared finite sampler levels do not match node support");
          }
        }
        groups[spec.group_id].push_back(Entry{node, child, std::move(spec), 0});
      }
    }
    std::vector<jags::Sampler*> out;
    try {
      for (auto& pair : groups) {
        auto& group = pair.second;
        if (group.size() != static_cast<std::size_t>(group.front().spec.group_size)) {
          throw std::runtime_error("Incomplete sampler declaration for group " + std::to_string(pair.first));
        }
        for (auto const& e : group) {
          if (e.spec.method != group.front().spec.method ||
              e.spec.group_size != group.front().spec.group_size ||
              e.spec.ns_prefix != group.front().spec.ns_prefix ||
              e.spec.coarse() != group.front().spec.coarse()) {
            throw std::runtime_error("Inconsistent block membership");
          }
        }
        std::sort(group.begin(), group.end(), [](auto const& a, auto const& b) { return a.id() < b.id(); });
        std::vector<StochasticNode*> block;
        block.reserve(group.size());
        for (auto& e : group) block.push_back(e.node);
        auto* graphView = new GraphView(block, graph);
        out.push_back(new Kernel(graphView, std::move(group), graph));
      }
    } catch (...) {
      for (auto* sampler : out) delete sampler;
      throw;
    }
    return out;
  }
};

class SamplerModule final : public jags::Module {
public:
  SamplerModule() : jags::Module("BayesTools") {
    insert(new Marker);
    insert(new Factory);
  }
  ~SamplerModule() override {
    unload();
    for (auto* factory : samplerFactories()) delete factory;
    for (auto* distribution : distributions()) delete distribution;
  }
};
static SamplerModule module;
}  // namespace bt

#define R_NO_REMAP
#include <Rinternals.h>

extern "C" SEXP bt_sampler_report(SEXP reset) {
  if (reset == R_NilValue) { bt::records.clear(); bt::capture = false; return R_NilValue; }
  if (TYPEOF(reset) != LGLSXP || XLENGTH(reset) != 1 || LOGICAL(reset)[0] == NA_LOGICAL) {
    Rf_error("Invalid sampler report request");
  }
  if (LOGICAL(reset)[0]) { bt::records.clear(); bt::capture = true; return R_NilValue; }
  SEXP result = PROTECT(Rf_allocVector(VECSXP, static_cast<R_xlen_t>(bt::records.size())));
  for (std::size_t k = 0; k < bt::records.size(); ++k) {
    auto& s = *bt::records[k];
    SEXP entry = PROTECT(Rf_allocVector(VECSXP, 3));
    SEXP meta = PROTECT(Rf_allocVector(REALSXP, 11));
    double fields[] = {
        static_cast<double>(s.id), static_cast<double>(s.chain), static_cast<double>(s.dimension),
        static_cast<double>(s.warm), static_cast<double>(s.warmAccepted), static_cast<double>(s.proposed),
        static_cast<double>(s.accepted), static_cast<double>(s.fallback), static_cast<double>(s.redraws),
        static_cast<double>(s.exact), static_cast<double>(s.levels)};
    std::copy_n(fields, 11, REAL(meta));
    SET_VECTOR_ELT(entry, 0, meta);
    SET_VECTOR_ELT(entry, 1, Rf_mkString(bt::kMethodNames[static_cast<int>(s.method)]));
    if (s.levels) {
      SEXP trace = PROTECT(Rf_allocMatrix(REALSXP, s.levels, static_cast<int>(s.probability.size() / s.levels)));
      std::copy(s.probability.begin(), s.probability.end(), REAL(trace));
      SET_VECTOR_ELT(entry, 2, trace);
      UNPROTECT(1);
    }
    SET_VECTOR_ELT(result, static_cast<R_xlen_t>(k), entry);
    UNPROTECT(2);
  }
  bt::records.clear();
  bt::capture = false;
  UNPROTECT(1);
  return result;
}
