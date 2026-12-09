#include "BTR2Orbit.h"
#include "BTR2OrbitKernel.h"
#include "BTSamplerDeclarations.h"
#include "../distributions/DBTR2OrbitMarker.h"

#include <BayesTools/sampler_declarations.h>

#include <JRmath.h>
#include <distribution/Distribution.h>
#include <graph/AggNode.h>
#include <graph/LogicalNode.h>
#include <graph/StochasticNode.h>
#include <model/Model.h>
#include <rng/RNG.h>
#include <sampler/GraphView.h>
#include <sampler/Sampler.h>

#include "BTR2OrbitReport.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <exception>
#include <iterator>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace jags {
  namespace BayesTools {

    namespace {

      namespace orbit_kernel = ::BayesTools::r2_orbit;

      const char *const r2_orbit_name = "BayesTools::R2Orbit";
      // the slice steps of S per move when a != A
      constexpr int share_steps = 3;

      // ---- counters and decisions, per compile generation and declaration
      // id, read by R (BayesTools_r2_orbit_report()). R starts a generation
      // before it compiles a model (BayesTools_r2_orbit_reset()) and keeps it
      // with the model, so a model compiled in between (a fit inside a
      // callback of another) leaves its counters alone. Each move of a
      // chain is skipped (an open flag not 0 or 1, a state outside the
      // domain, or a child's density not finite) or one of moves_closed,
      // moves_open and moves_orbit; each of those is rejected_domain (a
      // proposal outside the domain) or a proposal, which is accepted or
      // rejected_likelihood. exact_draws counts the orbit moves with a = A,
      // evaluations and exhausted the log-density evaluations and the slice
      // steps that ran out of doublings or shrinkages.

      enum Count {
        proposals, accepted, rejected_likelihood, rejected_domain, skipped, moves_closed, moves_open,
        moves_orbit, exact_draws, evaluations, exhausted, n_counts
      };
      const char *const count_names[n_counts] = {
        "proposals", "accepted", "rejected_likelihood", "rejected_domain", "skipped", "moves_closed",
        "moves_open", "moves_orbit", "exact_draws", "evaluations", "exhausted"
      };

      struct Counters {
        std::atomic<std::uint64_t> value[n_counts];
        Counters() { for (auto &v : value) v.store(0); }
        void add(Count which, std::uint64_t n = 1) { value[which].fetch_add(n, std::memory_order_relaxed); }
      };

      struct Decision {
        int id = 0;
        std::string status = "declined";
        std::string reason;
        std::string embedded;
        int units = 0;
        int claimed = 0;
        std::shared_ptr<Counters> counters;  // the owner's; none when declined
        bool taken = false;                  // read by R
      };

      struct Store {
        std::mutex mutex;
        int generation = 0;
        std::map<std::pair<int, int>, Decision> decisions;  // by (generation, id)
      };

      Store &store()
      {
        static Store instance;
        return instance;
      }

      void record(Decision const &decision)
      {
        Store &s = store();
        const std::lock_guard<std::mutex> lock(s.mutex);
        s.decisions[std::make_pair(s.generation, decision.id)] = decision;
      }

      // ---- the core and its move

      struct Core {
        int id = 0;
        unsigned int U = 0;
        StochasticNode *r = nullptr;
        std::vector<StochasticNode *> eta;
        Node const *open = nullptr;
        double a = 0.0, b = 0.0, A = 0.0;
        std::vector<double> alpha;
        std::unique_ptr<GraphView> view;   // r and the eta: the nodes the move writes
        unsigned int r_offset = 0;
        std::vector<unsigned int> eta_offset;
        std::vector<StochasticNode const *> children;  // their stochastic children, markers excepted
        std::shared_ptr<Counters> counters;
      };

      // Whether (r, eta) lies in the move's set: 0 < r < 1 (1 - r > 0), every
      // eta positive and finite, E = sum eta finite and, with an open unit,
      // E_o / E and W_o = r / (1 - r) E_o / E positive and finite, computed as
      // the graph computes them. The same test applies to the state and to a
      // proposal.
      bool in_domain(double r, std::vector<double> const &eta, std::vector<char> const &open, unsigned int n_open)
      {
        if (!(r > 0.0 && r < 1.0 && 1.0 - r > 0.0)) return false;
        double E = 0.0, E_o = 0.0;
        for (std::size_t u = 0; u < eta.size(); ++u) {
          if (!(eta[u] > 0.0 && std::isfinite(eta[u]))) return false;
          E += eta[u];
          if (open[u]) E_o += eta[u];
        }
        if (!(std::isfinite(E) && E > 0.0)) return false;
        if (n_open > 0) {
          const double share = E_o / E;
          const double W_o = r / (1.0 - r) * share;
          if (!(share > 0.0 && W_o > 0.0 && std::isfinite(W_o))) return false;
        }
        return true;
      }

      bool is_marker(StochasticNode const *node)
      {
        std::string const &name = node->distribution()->name();
        return name == sampler_declarations::r2_orbit_marker_name() ||
               name == sampler_declarations::block_marker_name() ||
               name == sampler_declarations::gate_marker_name();
      }

      // One sampler for r, the eta of a core and any node that shares a
      // declared block with them: the embedded samplers and the orbit move.
      // JAGS calls one sampler object for every chain, concurrently on a
      // threaded build, so a move keeps its working storage local.
      class R2OrbitOwner : public Sampler
      {
        std::vector<std::unique_ptr<Sampler> > _embedded;
        std::unique_ptr<Core> _core;

        // log of a Gamma(shape, 1) draw from the chain's generator.
        static double log_gamma(double shape, RNG *rng)
        {
          auto gamma = [rng](double s) { return rgamma(s, 1.0, rng); };
          auto uniform = [rng]() { return rng->uniform(); };
          return orbit_kernel::log_gamma_draw(shape, gamma, uniform);
        }

        void move(unsigned int chain, RNG *rng)
        {
          Core &c = *_core;
          Counters &n = *c.counters;
          const unsigned int U = c.U;
          std::vector<double> entry(c.view->length());
          c.view->getValue(entry, chain);
          const double r = entry[c.r_offset];
          std::vector<double> eta(U);
          std::vector<char> is_open(U);
          double const *open = c.open->value(chain);
          unsigned int n_open = 0;
          for (unsigned int u = 0; u < U; ++u) {
            eta[u] = entry[c.eta_offset[u]];
            if (open[u] == 1.0) {
              is_open[u] = 1;
              ++n_open;
            } else if (open[u] == 0.0) {
              is_open[u] = 0;
            } else {
              n.add(skipped);
              return;
            }
          }
          if (!in_domain(r, eta, is_open, n_open)) {
            n.add(skipped);
            return;
          }
          // the children's densities at the current state, for the
          // likelihood ratio; a state where one is not finite is skipped
          std::vector<double> density(c.children.size());
          for (std::size_t i = 0; i < c.children.size(); ++i) {
            density[i] = c.children[i]->logDensity(chain, PDF_LIKELIHOOD);
            if (!std::isfinite(density[i])) {
              n.add(skipped);
              return;
            }
          }

          auto uniform = [rng]() { return rng->uniform(); };
          auto exponential = [rng]() { return rng->exponential(); };
          auto gamma = [rng](double s) { return rgamma(s, 1.0, rng); };
          std::vector<double> eta_new(U);
          double r_new = r;
          if (n_open == 0) {
            // every unit closed: the prior of (r, eta)
            n.add(moves_closed);
            const double lx = log_gamma(c.a, rng), ly = log_gamma(c.b, rng);
            r_new = 1.0 / (1.0 + std::exp(ly - lx));
            for (unsigned int u = 0; u < U; ++u) eta_new[u] = std::exp(log_gamma(c.alpha[u], rng));
          } else if (n_open == U) {
            // every unit open: the scale E alone
            n.add(moves_open);
            double E = 0.0;
            for (double e : eta) E += e;
            const double shift = log_gamma(c.A, rng) - std::log(E);
            for (unsigned int u = 0; u < U; ++u) eta_new[u] = std::exp(std::log(eta[u]) + shift);
          } else {
            n.add(moves_orbit);
            double E_o = 0.0, G = 0.0, A_o = 0.0, A_c = 0.0;
            for (unsigned int u = 0; u < U; ++u) {
              if (is_open[u]) {
                E_o += eta[u];
                A_o += c.alpha[u];
              } else {
                G += eta[u];
                A_c += c.alpha[u];
              }
            }
            const double log_E_o = std::log(E_o), log_G = std::log(G);
            const double log_E = orbit_kernel::log_sum_exp(log_E_o, log_G);
            const double log_W_o = std::log(r) - std::log1p(-r) + log_E_o - log_E;
            const orbit_kernel::Conditional conditional = {c.a, c.b, A_o, A_c, log_W_o};
            const double log_E_new = log_gamma(c.A, rng);
            double log_s = 0.0, log_1ms = 0.0;
            unsigned long count_evaluations = 0, count_exhausted = 0;
            if (orbit_kernel::exact_case(c.a, c.A)) n.add(exact_draws);
            orbit_kernel::draw_share(conditional, log_E_o - log_G, share_steps, false, gamma, uniform, exponential,
                               &log_s, &log_1ms, &count_evaluations, &count_exhausted);
            n.add(evaluations, count_evaluations);
            n.add(exhausted, count_exhausted);
            // q_C' ~ Dirichlet(alpha_C), or q_C kept when a draw is not finite
            std::vector<double> log_gamma_c(U, 0.0);
            double log_sum = orbit_kernel::negative_infinity;
            bool fresh = true;
            for (unsigned int u = 0; u < U; ++u) {
              if (is_open[u]) continue;
              log_gamma_c[u] = log_gamma(c.alpha[u], rng);
              if (!std::isfinite(log_gamma_c[u])) fresh = false;
              log_sum = orbit_kernel::log_sum_exp(log_sum, log_gamma_c[u]);
            }
            for (unsigned int u = 0; u < U; ++u) {
              const double log_eta = std::log(eta[u]);
              if (is_open[u]) {
                eta_new[u] = std::exp(log_eta - log_E_o + log_E_new + log_s);
              } else {
                const double log_q = fresh && std::isfinite(log_sum) ? log_gamma_c[u] - log_sum : log_eta - log_G;
                eta_new[u] = std::exp(log_q + log_E_new + log_1ms);
              }
            }
            r_new = 1.0 / (1.0 + std::exp(log_s - log_W_o));
          }
          if (!in_domain(r_new, eta_new, is_open, n_open)) {
            n.add(rejected_domain);
            return;
          }

          // the likelihood ratio: each child's change paired with its own
          // value before the write
          n.add(proposals);
          std::vector<double> proposal(entry);
          proposal[c.r_offset] = r_new;
          for (unsigned int u = 0; u < U; ++u) proposal[c.eta_offset[u]] = eta_new[u];
          try {
            c.view->setValue(proposal, chain);
          } catch (...) {
            c.view->setValue(entry, chain);
            throw;
          }
          long double change = 0.0L;
          bool valid = true;
          for (std::size_t i = 0; i < c.children.size(); ++i) {
            const double difference = c.children[i]->logDensity(chain, PDF_LIKELIHOOD) - density[i];
            if (std::isnan(difference)) valid = false;
            change += static_cast<long double>(difference);
          }
          const double log_ratio = static_cast<double>(change);
          if (!valid || std::isnan(log_ratio) || !(log_ratio >= 0.0 || std::log(rng->uniform()) < log_ratio)) {
            c.view->setValue(entry, chain);
            n.add(rejected_likelihood);
            return;
          }
          n.add(accepted);
        }

      public:
        R2OrbitOwner(GraphView *view, std::vector<std::unique_ptr<Sampler> > embedded, std::unique_ptr<Core> core)
          : Sampler(view), _embedded(std::move(embedded)), _core(std::move(core))
        {
        }

        void update(unsigned int chain, RNG *rng) override
        {
          for (auto &sampler : _embedded) sampler->update(chain, rng);
          move(chain, rng);
        }

        bool isAdaptive() const override
        {
          bool adaptive = false;
          for (auto const &sampler : _embedded) adaptive = sampler->isAdaptive() || adaptive;
          return adaptive;
        }

        void adaptOff() override
        {
          for (auto &sampler : _embedded) sampler->adaptOff();
        }

        bool checkAdaptation() const override
        {
          bool done = true;
          for (auto const &sampler : _embedded) done = sampler->checkAdaptation() && done;
          return done;
        }

        std::string name() const override
        {
          return r2_orbit_name;
        }
      };

      // ---- the declaration

      // The scalar nodes of a reference: an aggregate of scalar nodes
      // (offsets 0), or a concatenation c(...) of scalar nodes.
      bool resolve_scalars(Node const *ref, std::vector<Node const *> &out)
      {
        out.clear();
        if (auto const *aggregate = dynamic_cast<AggNode const *>(ref)) {
          for (std::size_t i = 0; i < aggregate->parents().size(); ++i) {
            if (aggregate->parents()[i]->length() != 1 || aggregate->offsets()[i] != 0) return false;
            out.push_back(aggregate->parents()[i]);
          }
        } else if (auto const *logical = dynamic_cast<LogicalNode const *>(ref)) {
          const std::size_t n = logical->parents().size();
          std::vector<std::string> names;
          std::string tight = "c(", spaced = "c(";
          for (std::size_t i = 0; i < n; ++i) {
            names.push_back("x" + std::to_string(i));
            tight += (i == 0 ? "" : ",") + names.back();
            spaced += (i == 0 ? "" : ", ") + names.back();
          }
          const std::string text = logical->deparse(names);
          if (text != tight + ")" && text != spaced + ")" && text != "(" + tight + "))" && text != "(" + spaced + "))") {
            return false;
          }
          for (Node const *parent : logical->parents()) {
            if (parent->length() != 1) return false;
            out.push_back(parent);
          }
        } else {
          return false;
        }
        return out.size() == ref->length();
      }

      bool fixed_values(Node const *node, unsigned long length, std::vector<double> &out)
      {
        if (!node->isFixed() || node->length() != length) return false;
        out.assign(node->value(0), node->value(0) + length);
        return true;
      }

      bool close_to(double x, double y)
      {
        return std::fabs(x - y) <= 1e-12 * std::max(1.0, std::fabs(y));
      }

      // An unobserved scalar node of distribution `name`, without bounds, with
      // fixed parameters.
      bool plain_node(StochasticNode const *node, char const *name, unsigned int npar)
      {
        if (node == nullptr || node->distribution()->name() != name || node->length() != 1 ||
            isBounded(node) || node->isObserved(0) || node->parents().size() != npar) return false;
        for (Node const *parent : node->parents()) {
          if (!parent->isFixed() || parent->length() != 1) return false;
        }
        return true;
      }

      // The id of a marker (0 when it is not a fixed scalar).
      double marker_id(StochasticNode const *marker)
      {
        std::vector<double> id;
        return marker->parents().size() == 6 && fixed_values(marker->parents()[5], 1, id) ? id[0] : 0.0;
      }

      // The owner of the core that `marker` declares, or null with the reason
      // recorded in `decision`. `free` are the nodes still without a sampler,
      // `taken` those claimed by owners made in this call, `shared` the ids
      // of more than one marker.
      std::unique_ptr<Sampler> make_owner(StochasticNode const *marker, std::set<StochasticNode *> const &free,
                                          std::list<StochasticNode *> const &nodes,
                                          std::set<StochasticNode *> const &taken, std::set<double> const &shared,
                                          Graph const &graph, SamplerFactory const *factory, Decision &decision,
                                          std::vector<StochasticNode *> &claimed_out)
      {
        auto decline = [&decision](std::string const &reason) {
          decision.status = "declined";
          decision.reason = reason;
          return std::unique_ptr<Sampler>();
        };
        std::vector<Node const *> const &par = marker->parents();
        if (par.size() != 6 || !sampler_declarations::observed_zero(marker)) return decline("declaration: marker");
        std::vector<double> id;
        if (!fixed_values(par[5], 1, id) || !(id[0] >= 1.0 && id[0] <= 1.0e9 && id[0] == std::floor(id[0]))) {
          return decline("declaration: id");
        }
        decision.id = static_cast<int>(id[0]);
        // (the record and the counters are per id)
        if (shared.count(id[0])) return decline("declaration: the id of another declaration");

        auto core = std::unique_ptr<Core>(new Core());
        Core &c = *core;
        c.id = decision.id;
        c.r = dynamic_cast<StochasticNode *>(const_cast<Node *>(par[0]));
        if (!plain_node(c.r, "dbeta", 2)) {
          return decline("the total: not an untruncated dbeta with fixed parameters");
        }
        c.a = c.r->parents()[0]->value(0)[0];
        c.b = c.r->parents()[1]->value(0)[0];
        std::vector<Node const *> eta;
        if (!resolve_scalars(par[1], eta) || eta.size() < 2) return decline("declaration: the Gamma coordinates");
        c.U = static_cast<unsigned int>(eta.size());
        decision.units = static_cast<int>(c.U);
        for (Node const *node : eta) {
          auto *coordinate = dynamic_cast<StochasticNode *>(const_cast<Node *>(node));
          if (!plain_node(coordinate, "dgamma", 2) || coordinate->parents()[1]->value(0)[0] != 1.0) {
            return decline("a Gamma coordinate: not an untruncated dgamma(shape, 1) with a fixed shape");
          }
          c.eta.push_back(coordinate);
          c.alpha.push_back(coordinate->parents()[0]->value(0)[0]);
          c.A += c.alpha.back();
        }
        std::vector<double> ab, alpha;
        if (!fixed_values(par[3], 2, ab) || !fixed_values(par[4], c.U, alpha)) return decline("declaration: shapes");
        if (!close_to(ab[0], c.a) || !close_to(ab[1], c.b)) return decline("declaration: the Beta parameters differ from the total's");
        for (unsigned int u = 0; u < c.U; ++u) {
          if (!close_to(alpha[u], c.alpha[u])) return decline("declaration: the shapes differ from the Gamma coordinates'");
        }
        if (!(c.a > 0.0 && std::isfinite(c.a) && c.b > 0.0 && std::isfinite(c.b) && std::isfinite(c.A))) {
          return decline("declaration: shapes");
        }
        for (double shape : c.alpha) if (!(shape > 0.0 && std::isfinite(shape))) return decline("declaration: shapes");

        std::vector<StochasticNode *> members(1, c.r);
        members.insert(members.end(), c.eta.begin(), c.eta.end());
        if (std::set<StochasticNode *>(members.begin(), members.end()).size() != members.size()) {
          return decline("declaration: overlapping nodes");
        }
        c.open = par[2];
        if (c.open->length() != c.U) return decline("declaration: open flags");
        for (StochasticNode *member : members) {
          if (sampler_declarations::depends_on(c.open, member)) return decline("the open flags depend on a node of the core");
          if (!free.count(member) || taken.count(member)) return decline("a node of the core is sampled by another sampler");
          if (has_gate_marker(member)) return decline("a node of the core has a gate marker");
        }

        // the claimed nodes: the core and the free nodes of its declared blocks
        std::set<unsigned int> blocks;
        for (StochasticNode *member : members) {
          const unsigned int block = block_id(member);
          if (block != 0) blocks.insert(block);
        }
        std::set<StochasticNode *> claimed_set(members.begin(), members.end());
        if (!blocks.empty()) {
          for (StochasticNode *node : nodes) {
            if (claimed_set.count(node) || !blocks.count(block_id(node))) continue;
            if (taken.count(node)) return decline("a node of the core shares a declared block with another core");
            claimed_set.insert(node);
          }
        }
        // in the order of the free nodes, for the embedded factories
        std::vector<StochasticNode *> claimed;
        for (StochasticNode *node : nodes) if (claimed_set.count(node)) claimed.push_back(node);
        decision.claimed = static_cast<int>(claimed.size());
        // an observed dsum needs all its parents in one sampler of its own
        // (bugs::RealDSum), which the factories offered only the claimed
        // nodes cannot make
        for (StochasticNode *node : claimed) {
          for (StochasticNode const *child : *node->stochasticChildren()) {
            if (isObserved(child) && child->distribution()->name() == "dsum") {
              return decline("a node of the core is a parent of an observed dsum");
            }
          }
        }

        try {
          c.view.reset(new GraphView(members, graph, true));
        } catch (std::exception const &) {
          return decline("the core view");
        }
        {
          std::map<StochasticNode const *, unsigned int> offset;
          unsigned int position = 0;
          for (StochasticNode *node : c.view->nodes()) {
            offset[node] = position;
            position += static_cast<unsigned int>(node->length());
          }
          c.r_offset = offset[c.r];
          for (StochasticNode *node : c.eta) c.eta_offset.push_back(offset[node]);
          for (StochasticNode *child : c.view->stochasticChildren()) {
            if (!is_marker(child)) c.children.push_back(child);
          }
        }

        // the claimed nodes' ordinary samplers: the factories after this
        // one, asked as the model asks them (each until it returns nothing)
        std::vector<std::unique_ptr<Sampler> > embedded;
        std::string names;
        try {
          std::list<StochasticNode *> remaining(claimed.begin(), claimed.end());
          std::list<SamplerFactory *> const &factories = Model::samplerFactories();
          auto it = std::find(factories.begin(), factories.end(), factory);
          if (it == factories.end()) return decline("the orbit factory is not registered");
          for (++it; it != factories.end() && !remaining.empty(); ++it) {
            if (!(*it)->isActive()) continue;
            for (;;) {
              std::vector<Sampler *> made = (*it)->makeSamplers(remaining, graph);
              if (made.empty()) break;
              bool inside = true;
              for (Sampler *sampler : made) {
                embedded.emplace_back(sampler);
                for (StochasticNode *node : sampler->nodes()) {
                  if (std::find(remaining.begin(), remaining.end(), node) == remaining.end()) inside = false;
                  remaining.remove(node);
                }
              }
              if (!inside) return decline("an embedded sampler claims a node outside the core");
              if (remaining.empty()) break;
            }
          }
          if (!remaining.empty()) return decline("no sampler for a node of the core");
        } catch (std::exception const &error) {
          return decline(std::string("embedded samplers: ") + error.what());
        }
        for (auto const &sampler : embedded) names += (names.empty() ? "" : ",") + sampler->name();

        std::unique_ptr<GraphView> outer;
        try {
          outer.reset(new GraphView(claimed, graph, true));
        } catch (std::exception const &) {
          return decline("the owner view");
        }
        c.counters = std::make_shared<Counters>();
        decision.counters = c.counters;
        std::unique_ptr<Sampler> owner(new R2OrbitOwner(outer.release(), std::move(embedded), std::move(core)));
        decision.status = "owned";
        decision.reason.clear();
        decision.embedded = names;
        claimed_out = claimed;
        return owner;
      }
    }

    std::vector<Sampler *> R2OrbitFactory::makeSamplers(
        std::list<StochasticNode *> const &nodes, Graph const &graph) const
    {
      std::vector<Sampler *> samplers;
      std::vector<StochasticNode const *> markers;
      for (StochasticNode *node : nodes) {
        for (StochasticNode const *child : *node->stochasticChildren()) {
          if (child->distribution()->name() != r2_orbit_marker_name) continue;
          if (child->parents().empty() || child->parents()[0] != node) continue;
          markers.push_back(child);
        }
      }
      if (markers.empty()) return samplers;

      std::set<StochasticNode *> free(nodes.begin(), nodes.end());
      std::set<StochasticNode *> taken;
      std::set<double> seen, shared;
      for (StochasticNode const *marker : markers) {
        if (!seen.insert(marker_id(marker)).second) shared.insert(marker_id(marker));
      }
      try {
        for (StochasticNode const *marker : markers) {
          Decision decision;
          std::vector<StochasticNode *> claimed;
          std::unique_ptr<Sampler> owner = make_owner(marker, free, nodes, taken, shared, graph, this, decision,
                                                      claimed);
          record(decision);
          if (owner) {
            taken.insert(claimed.begin(), claimed.end());
            samplers.push_back(owner.release());
          }
        }
      }
      catch (...) {
        for (Sampler *sampler : samplers) delete sampler;
        throw;
      }
      return samplers;
    }

    std::string R2OrbitFactory::name() const
    {
      return r2_orbit_name;
    }

    R2OrbitFactory *r2_orbit_factory()
    {
      static R2OrbitFactory factory;
      return &factory;
    }
  }
}

namespace jags {
  namespace BayesTools {

    int r2_orbit_reset()
    {
      Store &s = store();
      const std::lock_guard<std::mutex> lock(s.mutex);
      // drop the entries of models that are gone (an owner no longer holds
      // the counters) and the declines R has read
      for (auto it = s.decisions.begin(); it != s.decisions.end();) {
        Decision const &d = it->second;
        const bool gone = d.counters ? d.counters.use_count() == 1 : d.taken;
        it = gone ? s.decisions.erase(it) : std::next(it);
      }
      return ++s.generation;
    }

    R2OrbitReport r2_orbit_report(int generation, bool clear)
    {
      R2OrbitReport out;
      out.count_names.assign(count_names, count_names + n_counts);
      Store &s = store();
      const std::lock_guard<std::mutex> lock(s.mutex);
      for (auto &entry : s.decisions) {
        if (entry.first.first != generation) continue;
        Decision &d = entry.second;
        d.taken = true;
        out.id.push_back(d.id);
        out.status.push_back(d.status);
        out.reason.push_back(d.reason);
        out.embedded.push_back(d.embedded);
        out.units.push_back(d.units);
        out.claimed.push_back(d.claimed);
        std::vector<double> values(n_counts, 0.0);
        for (int k = 0; d.counters && k < n_counts; ++k) {
          std::atomic<std::uint64_t> &counter = d.counters->value[k];
          values[k] = static_cast<double>(clear ? counter.exchange(0) : counter.load());
        }
        out.counts.push_back(values);
      }
      return out;
    }
  }
}
