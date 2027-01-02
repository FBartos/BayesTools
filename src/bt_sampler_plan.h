#ifndef BAYESTOOLS_SAMPLER_PLAN_H
#define BAYESTOOLS_SAMPLER_PLAN_H

#include <graph/Graph.h>
#include <graph/Node.h>
#include <graph/StochasticNode.h>
#include <model/BUGSModel.h>
#include <model/NodeArray.h>
#include <model/NodeArraySubset.h>
#include <sarray/Range.h>

#include "budget_sweep.h"
#include "normal_sweep.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

namespace bt {

enum class SamplerMethod : int {
  kGated = 1,
  kFactor = 2,
  kCorrected = 3,
  kBlock = 4,
  kGatedBlock = 5,
  kScreen = 6,
  kReadout = 7,
  kGaussian = 8,
  kBias = 9,
  kLocation = 10,
  kCluster = 11,
  kScale = 12,
  kOrbit = 13,
  kElliptical = 14,
  kReduced = 15,
  kComponents = 16
};

enum class SamplerRole : int {
  kIntercept = 1,
  kCoefficient = 2,
  kSpread = 3,
  kParameter = 4,
  kIndicator = 5,
  kBranch = 6,
  kSlope = 7,
  kWeight = 8,
  kInnovation = 9
};

enum class WorkingChartKind : int {
  kNone = 0,
  kScalarPrec = 1,
  kScalarSeSpread = 2,
  kClusterPrec = 3,
  kClusterBlock1x1 = 4,
  kBlockFixedChol = 5,
  kBlockDynamicCov = 6,
  kBlockEig2 = 7,
  kBlockDynamicChol = 8,
  kClusterBlockCov = 9
};

enum class PredictorMode : int {
  kNode = 0,
  kFixedDesign = 1
};

inline constexpr const char* kMethodNames[] = {
    "",
    "GatedSlice",
    "FactorSlice",
    "CorrectedSlice",
    "CorrectedBlock",
    "GatedCorrectedBlock",
    "ScreenedFinite",
    "FiniteReadout",
    "GaussianJoint",
    "IndependentBiasJoint",
    "LocationBlock",
    "JointCluster",
    "LocationScale",
    "R2Orbit",
    "EllipticalSlice",
    "GaussianReduced",
    "VarianceComponents"};

inline std::string qualified_method_name(const std::string& ns_prefix, SamplerMethod method) {
  const int idx = static_cast<int>(method);
  const char* mname = (idx >= 1 && idx <= 16) ? kMethodNames[idx] : "Unknown";
  return (ns_prefix.empty() ? std::string("BayesTools") : ns_prefix) + "::" + mname;
}

// Parse a JAGS node/subset expression such as:
//   "mu", "prec[]", "M1[,]", "whiteVar[3]", "part1[1:3]", "M1[1,1]"
// into its base variable name and jags::Range. Never modifies the model.
struct ParsedVarExpr {
  std::string name;
  jags::Range range;
  bool has_brackets = false;
  std::vector<std::pair<unsigned long, unsigned long>> slices;  // (0,0) = whole dim
};

inline ParsedVarExpr parse_var_expr(const std::string& expr) {
  auto trim = [](const std::string& s) {
    std::size_t a = 0, b = s.size();
    while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
  };
  const std::string s = trim(expr);
  if (s.empty()) throw std::runtime_error("Empty JAGS node reference");
  ParsedVarExpr out;
  const std::size_t lb = s.find('[');
  if (lb == std::string::npos) {
    out.name = s;
    return out;
  }
  if (s.back() != ']') throw std::runtime_error("Malformed JAGS node index: " + expr);
  out.name = trim(s.substr(0, lb));
  if (out.name.empty()) throw std::runtime_error("Missing variable name in JAGS reference: " + expr);
  out.has_brackets = true;
  const std::string inside = s.substr(lb + 1, s.size() - lb - 2);
  // Split inside by ','
  std::size_t pos = 0;
  while (true) {
    const std::size_t comma = inside.find(',', pos);
    const std::string tok = trim(comma == std::string::npos ? inside.substr(pos)
                                                            : inside.substr(pos, comma - pos));
    if (tok.empty()) {
      out.slices.emplace_back(0UL, 0UL);
    } else {
      const std::size_t colon = tok.find(':');
      auto parse_idx = [&](const std::string& num) -> unsigned long {
        const std::string t = trim(num);
        if (t.empty()) throw std::runtime_error("Empty index in JAGS reference: " + expr);
        for (char c : t) {
          if (!std::isdigit(static_cast<unsigned char>(c))) {
            throw std::runtime_error("Non-numeric index in JAGS reference: " + expr);
          }
        }
        const unsigned long v = std::stoul(t);
        if (v == 0UL) throw std::runtime_error("Zero index in JAGS reference: " + expr);
        return v;
      };
      if (colon == std::string::npos) {
        const unsigned long idx = parse_idx(tok);
        out.slices.emplace_back(idx, idx);
      } else {
        const unsigned long lo = parse_idx(tok.substr(0, colon));
        const unsigned long hi = parse_idx(tok.substr(colon + 1));
        if (hi < lo) throw std::runtime_error("Descending range in JAGS reference: " + expr);
        out.slices.emplace_back(lo, hi);
      }
    }
    if (comma == std::string::npos) break;
    pos = comma + 1;
  }
  return out;
}

// Read-only reference to a resolved JAGS NodeArraySubset (no graph mutation).
struct NodeRef {
  std::string expr;
  std::shared_ptr<jags::NodeArraySubset> subset;
  std::size_t len = 0;

  bool empty() const noexcept { return !subset; }

  void read(unsigned int chain, std::vector<double>& out) const {
    if (!subset) throw std::runtime_error("Attempted to read unbound JAGS node reference");
    std::vector<double> vals = subset->value(chain);
    out.assign(vals.begin(), vals.end());
  }

  double read_scalar(unsigned int chain) const {
    if (!subset || len != 1) {
      throw std::runtime_error("Expected scalar JAGS node reference: " + expr);
    }
    const std::vector<double> vals = subset->value(chain);
    return vals[0];
  }

  void validate_informative(const jags::Graph& graph) const {
    if (!subset) return;
    for (const jags::Node* nd : subset->nodes()) {
      if (!nd) throw std::runtime_error("Missing element node in JAGS reference: " + expr);
      if (!nd->isFixed() && !graph.contains(const_cast<jags::Node*>(nd))) {
        throw std::runtime_error("Sampler node reference is not in the informative JAGS graph: " + expr);
      }
    }
  }
};

inline NodeRef resolve_node_ref(jags::BUGSModel& bm, const std::string& expr) {
  const ParsedVarExpr parsed = parse_var_expr(expr);
  jags::NodeArray* arr = bm.symtab().getVariable(parsed.name);
  if (!arr) throw std::runtime_error("Unknown JAGS variable in sampler plan: " + expr);
  jags::Range range;
  if (parsed.has_brackets) {
    const auto& arr_dim = arr->range().dim(false);
    if (parsed.slices.size() != arr_dim.size()) {
      // Allow "x[]" on a scalar or multidimensional array only when single empty slice.
      if (!(parsed.slices.size() == 1 && parsed.slices[0].first == 0UL && parsed.slices[0].second == 0UL)) {
        throw std::runtime_error("Dimension mismatch in JAGS node reference: " + expr);
      }
    } else {
      bool all_empty = true;
      for (const auto& sl : parsed.slices) {
        if (sl.first != 0UL) { all_empty = false; break; }
      }
      if (!all_empty) {
        std::vector<std::vector<unsigned long>> scope(arr_dim.size());
        for (std::size_t d = 0; d < arr_dim.size(); ++d) {
          const unsigned long lo = parsed.slices[d].first == 0UL ? 1UL : parsed.slices[d].first;
          const unsigned long hi = parsed.slices[d].second == 0UL ? arr_dim[d] : parsed.slices[d].second;
          if (hi > arr_dim[d]) {
            throw std::runtime_error("Index out of bounds in JAGS node reference: " + expr);
          }
          scope[d].reserve(hi - lo + 1UL);
          for (unsigned long k = lo; k <= hi; ++k) scope[d].push_back(k);
        }
        range = jags::Range(scope);
      }
    }
  }
  auto subset = std::make_shared<jags::NodeArraySubset>(arr, range);
  const auto miss = subset->missing();
  if (std::any_of(miss.begin(), miss.end(), [](bool m) { return m; })) {
    throw std::runtime_error("JAGS node reference contains missing cells: " + expr);
  }
  const std::size_t len = static_cast<std::size_t>(subset->length());
  if (len == 0) throw std::runtime_error("Empty JAGS node reference: " + expr);
  return NodeRef{expr, std::move(subset), len};
}

inline jags::StochasticNode* resolve_stochastic_target(jags::BUGSModel& bm, const std::string& expr) {
  const NodeRef ref = resolve_node_ref(bm, expr);
  const auto unique_nodes = ref.subset->nodes();
  const auto all_nodes = ref.subset->allnodes();
  if (unique_nodes.size() != 1 || !unique_nodes[0] || !unique_nodes[0]->isStochastic() ||
      unique_nodes[0]->isFixed() || all_nodes.size() != unique_nodes[0]->length()) {
    throw std::runtime_error("Expected one complete unobserved stochastic node: " + expr);
  }
  auto* snode = dynamic_cast<jags::StochasticNode*>(const_cast<jags::Node*>(unique_nodes[0]));
  if (!snode) throw std::runtime_error("Target node is not a StochasticNode: " + expr);
  return snode;
}

inline const jags::Node* resolve_scalar_node(jags::BUGSModel& bm, const std::string& expr) {
  const NodeRef ref = resolve_node_ref(bm, expr);
  const auto unique_nodes = ref.subset->nodes();
  if (unique_nodes.size() != 1 || !unique_nodes[0] || unique_nodes[0]->length() != 1 || ref.len != 1) {
    throw std::runtime_error("Expected one scalar JAGS node: " + expr);
  }
  return unique_nodes[0];
}

// Compute the exact set of informative nodes in a compiled BUGSModel
// (ancestors of all observed stochastic nodes, matching JAGS Model.cc).
inline std::unordered_set<const jags::Node*> compute_informative_nodes(jags::BUGSModel& bm) {
  std::unordered_set<const jags::Node*> seen;
  std::vector<const jags::Node*> stack;
  for (jags::StochasticNode* sn : bm.stochasticNodes()) {
    if (!jags::isObserved(sn)) continue;
    if (seen.insert(sn).second) stack.push_back(sn);
  }
  while (!stack.empty()) {
    const jags::Node* cur = stack.back();
    stack.pop_back();
    for (const jags::Node* p : cur->parents()) {
      if (p && seen.insert(p).second) stack.push_back(p);
    }
  }
  return seen;
}

struct FixedDesignTerm {
  bool is_fixed = false;
  double fixed_value = 0.0;
  NodeRef node;
};

struct GaussianPlanData {
  std::size_t n = 0;
  std::size_t p = 0;
  std::size_t m = 0;
  std::vector<double> y;
  std::vector<double> X;
  std::vector<double> fixed_offset;
  std::vector<double> mean;
  std::vector<double> sd;
  std::vector<int> group;
  std::vector<double> inclusion;
  std::vector<double> membership;  // 1-based cluster IDs as double for GaussianClusters
  NodeRef prec_ref;
  NodeRef loading_ref;
  NodeRef offset_ref;
  bool clustered = false;
  // With known variances the precision is 1/(variance + tau^2) for the scale
  // of the group, and with a slope its coordinate adds slope*x to the mean.
  // Both are then evaluated without the graph.
  std::vector<double> variance, slope;
};

// One unit of a variance budget: positions of its coordinates in the
// sampler group, and the entries of the covariance factors that its random
// half scales, or the normal coefficients whose variance it is.
struct BudgetUnitRefs {
  int cell = -1;                   // the scale of a normal coefficient whose variance is the fixed half
  int term = -1;                   // the unit of normal coefficients with this coefficient
  int random_cell = -1;            // these for the random half
  int random_term = -1;
  int share = -1;
  int gate = -1;
  int table_bit = -1;
  double log_odds = 0.0;
  std::vector<int> coordinates;
  std::vector<std::size_t> loadings;
  bool random_always = false;
  std::vector<NodeRef> random_gates;
};

// Coordinate of a coefficient: beta = factor*x, times the residual SD
// unless 'raw'.
// A coefficient is 'factor' times its coordinate x, or times the log(x),
// logit(x) or log(x - 1) of a parameter of the likelihood.
struct CoefficientRef {
  enum Link { kIdentity, kLog, kLogit, kLogMinusOne };
  int position = 0;
  std::size_t column = 0;
  double factor = 1.0;
  bool raw = true;
  Link link = kIdentity;

  double value(double x) const {
    return link == kLog ? std::log(x) : link == kLogit ? std::log(x) - std::log1p(-x) : link == kLogMinusOne ? std::log(x - 1.) : x;
  }
  double inverse(double u) const {
    return link == kLog ? std::exp(u) : link == kLogit ? 1./(1. + std::exp(-u)) : link == kLogMinusOne ? 1. + std::exp(u) : u;
  }
  // The logarithm of the derivative of the inverse
  double log_slope(double u) const {
    return link == kIdentity ? 0. : link == kLogit ? -std::abs(u) - 2.*std::log1p(std::exp(-std::abs(u))) : u;
  }
};

// Coefficients with normal priors given their scales. An innovation has the
// coordinate beta/(prior SD), up to its sign.
struct NormalRefs {
  struct Unit {
    int gate = -1;
    int table_bit = -1;
    double log_odds = 0.0;
  };
  struct Scale {
    int position = -1;             // -1: a latent scale, or one of the budget
    double power = 1.0;            // the scale as a power of its coordinate
    int unit = -1;                 // the square root of the fixed half of this budget unit
    bool random = false;           // or of its random half
    bool common = false;           // one multiplier of all scales of the budget
  };
  std::vector<CoefficientRef> columns;
  std::vector<char> innovation;
  std::vector<Unit> units;
  std::vector<Scale> scales;
};

// SD of random effects with a prior of its own. The loadings it scales are
// proportional to factor*x^power, divided by the residual SD when 'raw'.
struct SpreadRef {
  int position = 0;
  double power = 1.0;
  double factor = 1.0;
  bool raw = true;
  std::vector<std::size_t> loadings;
  std::vector<NodeRef> gate;       // empty when it is always present
};

// The only correlation parameter of a block of random effects. 'loadings'
// is the lower triangle of its covariance factor by column. The SDs of the
// block are the random half of a budget unit, or have priors of their own.
struct CorrelationRef {
  int position = 0;
  std::size_t size = 0;
  std::vector<std::size_t> loadings;
  int unit = -1;
  std::vector<std::size_t> spreads;
};

// Joint sampler of a reduced Gaussian likelihood
struct ReducedPlanData {
  budget::Prior prior;
  std::vector<BudgetUnitRefs> units;
  normal::Prior normal;
  NormalRefs normal_refs;
  std::vector<CoefficientRef> direct;      // any other prior
  std::vector<SpreadRef> spreads;
  std::vector<CorrelationRef> correlations;
  bool sticks = false;
  std::vector<char> logit;         // coordinates that hold the logit of a fraction
  int sd = -1;
  double sd_power = 1.0;           // residual SD as a power of its coordinate
  int sweeps = 1;
  std::vector<double> table;       // probability of a state, by its cell
  std::vector<std::size_t> stride; // of every table gate in the cell index
  std::vector<NodeRef> table_gates;
  struct Components {
    int unit = -1;
    double scale = 1.;
    std::vector<int> sticks, gates;
    bool exchange = false;
  } components;
  bool joint_beta = false;           // Bernoulli model with a random intercept
  int latent = -1;                 // latent variables of the likelihood
  int shape = -1;                  // coordinate of its shape parameter
  NodeRef plan, beta, state, scale, loading, rows, shape_value;
  // A likelihood with several linear predictors (row_families.h)
  std::size_t predictor = 0;       // the number of the own one
  int effects = -1;                // innovations of its group effects
  std::vector<int> gates;          // gates of its group effects
  std::vector<int> thresholds;     // of ordered categories
  struct Positive { int position; std::size_t scalar; double power; };
  std::vector<Positive> positive;  // parameters without a predictor, as powers of their coordinates
  NodeRef data, linear, scalar;
};

struct WorkingChartData {
  WorkingChartKind kind = WorkingChartKind::kNone;
  PredictorMode pred_mode = PredictorMode::kNode;
  std::size_t n = 0;
  std::size_t p = 0;
  std::vector<double> y;
  std::vector<double> X;
  std::vector<double> weight;
  std::vector<double> se;
  bool use_spread = false;
  std::vector<int> rows;           // 1-based permutation of predictor/blocks (empty = identity)
  std::vector<double> fixed_chol;  // [-n, L_colmajor...] for kBlockFixedChol
  std::vector<int> block_sizes;    // for kBlockDynamicCov
  std::vector<double> membership;  // 1-based cluster IDs as double for cluster charts

  NodeRef predictor_ref;
  std::vector<double> fixed_design_X;
  std::vector<FixedDesignTerm> fixed_design_terms;
  NodeRef prec_ref;
  NodeRef spread_ref;
  NodeRef loading_ref;
  std::vector<NodeRef> cov_blocks;
  // For kBlockEig2: rotated two-component covariance V_h + a_h I + b_h 1 1^T.
  std::vector<int> eig_has_Q;
  std::vector<double> eig_Q;
  std::vector<double> eig_lam;
  std::vector<double> eig_u;
  std::vector<NodeRef> eig_a_refs;
  std::vector<NodeRef> eig_b_refs;
};

struct TransportCoefData {
  bool active = false;
  double mean = 0.0;
  double sd = 0.0;
  int col = 0;  // 1-based column in working chart
};

struct OrbitData {
  bool is_root = false;
  double a = 0.0;
  double b = 0.0;
  double alpha = 0.0;
};

struct ResolvedEntry {
  jags::StochasticNode* node = nullptr;
  const jags::Node* gate = nullptr;
  std::vector<int> active_levels;  // empty => always active
  int site_id = 0;
  SamplerRole role = SamplerRole::kIntercept;
  int levels = 0;
  double scale = 1.0;
  double shift = 0.0;
  bool inactive_likelihood_invariant = false;
  TransportCoefData transport;
  std::shared_ptr<WorkingChartData> working;
  OrbitData orbit;
  int start = 0;

  int id() const noexcept { return site_id; }

  bool active(double value) const {
    if (active_levels.empty()) return true;
    const int iv = static_cast<int>(value);
    if (static_cast<double>(iv) != value) return false;
    return std::find(active_levels.begin(), active_levels.end(), iv) != active_levels.end();
  }

  bool active(unsigned int chain) const {
    if (active_levels.empty() || !gate) return true;
    return active(*gate->value(chain));
  }
};

// The variances at the ends of a tree of shares: the total is root^2
struct VarianceTree {
  jags::StochasticNode* root = nullptr;           // SD of the sum of all leaves
  std::vector<jags::StochasticNode*> shares;
  std::vector<int> paths;                         // leaves x shares: 1 share, -1 remainder, 0 not on the path
  std::size_t leaves = 0;
};

struct ResolvedGroup {
  int group_id = 0;
  SamplerMethod method = SamplerMethod::kGated;
  std::string ns_prefix;
  bool coarse = false;
  bool exchange = false;
  bool readout = false;
  double min_acceptance = 0.0;
  double grid_mean = 0.0;
  double grid_var = 0.0;
  double grid_log_weight = 0.0;
  int max_rules = 3;
  int scale_share_mode = -1;
  std::vector<ResolvedEntry> entries;
  std::shared_ptr<GaussianPlanData> gaussian;
  std::shared_ptr<ReducedPlanData> reduced;
  std::shared_ptr<VarianceTree> components;
  std::vector<double> prior_probs;
  bool prior_only = false;
};

// Random effects with sampled standard normal innovations, by group and then
// coefficient. The loading times the factor (lower triangle by row, empty for
// one coefficient) maps the innovations of a group to its effects.
struct EffectBlock {
  // Fixed effects that share an inclusion indicator, and the directions
  // (columns x directions) along which they stay inside the design of the block
  struct Unit {
    int gate = -1;                                // -1: always included
    bool whole = false;                           // the gate controls nothing else, so it can switch
    std::vector<int> columns;                     // positions in the coefficients
    std::vector<double> combination;
    std::vector<double> weights;                  // (groups x size) x directions
  };
  std::size_t groups = 0;
  std::size_t size = 0;
  std::vector<jags::StochasticNode*> innovations;
  std::vector<jags::StochasticNode*> covariance;  // parameters of the factor alone
  NodeRef loading;
  NodeRef factor;
  std::vector<std::vector<int>> observed;         // coefficients in the data of each group
  int leaf = -1;                                  // its variance in the tree of shares
  std::vector<int> rows;                          // group of every estimate
  std::vector<double> design;                     // of one coefficient, by estimate
  std::vector<double> group_factor;               // of independent groups, or empty
  std::vector<Unit> units;
};

// Two effects with innovations z and w and SDs r and s. Of the same groups:
// independent pairs, in which U'z and V'w add up to r*U'z + s*D*V'w. Of other
// groups: r*z + U*d and s*w - V*d leave the data unchanged for every d, with
// U'U = I and V'V = D.
struct EffectPair {
  std::size_t blocks[2] = {0, 0};
  jags::StochasticNode* gates[2] = {nullptr, nullptr};  // null: always included
  bool free[2] = {false, false};                        // the gate can switch
  bool same = true;
  std::vector<double> left, size, right;                // U, D and V by column
  // The innovations that no shift reaches. For independent groups they are
  // orthogonal to 'along' in every set of groups. For correlated groups, they
  // have the orthonormal 'basis', which stands for the effects 'effect'.
  struct Rest {
    std::vector<double> along;
    std::vector<int> set;
    std::vector<double> basis, effect;
    bool known() const { return !along.empty() || !basis.empty(); }
  };
  Rest rest[2];
};

// Joint moves of fixed effects, variances and random effects
struct EffectPlanData {
  std::vector<jags::StochasticNode*> coefficients;
  std::vector<jags::StochasticNode*> gates;
  VarianceTree scale;
  std::vector<jags::StochasticNode*> leaf_gates;  // by leaf, or empty
  std::vector<int> leaf_free;                     // the gate can switch
  // A normal approximation of the likelihood for proposals: estimates, their
  // means and their precisions. Empty without one.
  std::vector<double> y;
  NodeRef mean, precision;
  std::vector<EffectBlock> blocks;
  std::vector<EffectPair> pairs;
};

// A mixture of models: switches with consecutive integer levels, and the
// continuous parameters that they control
struct JumpPlanData {
  // Scalar Gaussian innovations are proposed conditionally on the fitted
  // parameters. Only the branches in labels use the selection weights.
  struct Clusters {
    std::vector<jags::StochasticNode*> innovations;
    std::vector<int> group, labels;
    std::vector<double> y, se, cuts;
    double sign;
    NodeRef mean, precision, loading, branch;
    std::vector<NodeRef> weights;
  };
  std::shared_ptr<const Clusters> clusters;
  struct Coordinate {
    jags::StochasticNode* node = nullptr;
    double scale = 1.0;
    int owner = -1;             // position of its switch, or -1: always in the model
    std::vector<int> levels;    // of the switch that keep the parameter in the model
  };
  std::vector<jags::StochasticNode*> switches;
  std::vector<Coordinate> coordinates;
};

// An average over Gaussian branches, some with a positive slope. The
// coefficients of each sampled block are stored by group, then by column.
struct AveragePlan {
  enum Type { FixedCorrelation, FreeCorrelation, Nested, Cluster, SplitCluster, Diagonal };
  Type type;
  std::vector<jags::StochasticNode*> nodes;
  std::vector<int> gates, group, second;
  std::vector<double> design, variance, diagonal;
  std::vector<NodeRef> sticks;
  // Optional proposal for switching the sampled component under selection.
  std::vector<double> observed;
  std::vector<NodeRef> weight;
  NodeRef mean, precision;
};

// Gated coefficients, their Bernoulli switches and standard-normal
// innovations. Only the rows of the surrogate likelihood are independent.
struct JointGatePlan {
  std::vector<jags::StochasticNode*> nodes;
  std::vector<int> sizes, membership, labels;
  std::vector<double> X, y, se, cuts;
  double sign = 1.0;
  NodeRef mean, precision, branch;
  std::vector<NodeRef> weights, loadings;
};

struct ResolvedPlan {
  std::vector<ResolvedGroup> groups;
  std::shared_ptr<EffectPlanData> effects;
  std::shared_ptr<JumpPlanData> jumps;
  std::shared_ptr<AveragePlan> average;
  std::shared_ptr<JointGatePlan> joint_gates;
};

}  // namespace bt

#endif  // BAYESTOOLS_SAMPLER_PLAN_H
