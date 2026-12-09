#include "BTImproperCheck.h"
#include "../distributions/DBTJeffreys.h"

#include <BayesTools/sampler_declarations.h>

#include <distribution/Distribution.h>
#include <graph/DeterministicNode.h>
#include <graph/StochasticNode.h>
#include <model/Model.h>
#include <module/ModuleError.h>

#include <algorithm>
#include <set>
#include <string>
#include <vector>

namespace jags {
  namespace BayesTools {

    char const *const improper_uninformed_message =
      "BayesTools: no observed data depend on this node, which has an improper prior";

    namespace {

      const char *const improper_check_name = "BayesTools::ImproperCheck";

      bool has_improper_prior(StochasticNode const *node)
      {
        std::string const &name = node->distribution()->name();
        return name == "dbt_jeffreys_location" || name == "dbt_jeffreys_scale";
      }

      // A distribution with a fixed support of a single point. Normalized, it
      // is a point mass, whose density at that point is 1 whatever its
      // parents are.
      bool is_point_mass(StochasticNode const *node)
      {
        if (!isSupportFixed(node)) return false;
        const unsigned long length = node->length();
        std::vector<double> lower(length), upper(length);
        node->support(lower.data(), upper.data(), length, 0);
        for (unsigned long i = 0; i < length; ++i) {
          if (!(lower[i] == upper[i])) return false;
        }
        return true;
      }

      // A sampler marker: the BayesTools gate, block and orbit markers
      // (src/distributions/DBTSamplerMarker.h, DBTR2OrbitMarker.h), whatever
      // the validity of their declaration, and package markers, which
      // JAGS_fit() requires to be normalized point masses at zero. Readout
      // markers and package tags are terminal deterministic nodes, which
      // never lead to data.
      bool is_sampler_marker(StochasticNode const *node)
      {
        std::string const &name = node->distribution()->name();
        return name == sampler_declarations::gate_marker_name() ||
               name == sampler_declarations::block_marker_name() ||
               name == sampler_declarations::r2_orbit_marker_name() ||
               is_point_mass(node);
      }

      // Whether an observed stochastic node other than a sampler marker is a
      // descendant of `node`, through deterministic nodes and unobserved
      // stochastic nodes.
      bool has_data_below(StochasticNode *node)
      {
        std::vector<Node *> stack(1, node);
        std::set<Node const *> visited;
        visited.insert(node);
        while (!stack.empty()) {
          Node *current = stack.back();
          stack.pop_back();
          for (StochasticNode *child : *current->stochasticChildren()) {
            if (!visited.insert(child).second || is_sampler_marker(child)) continue;
            if (isObserved(child)) return true;
            stack.push_back(child);
          }
          for (DeterministicNode *child : *current->deterministicChildren()) {
            if (visited.insert(child).second) stack.push_back(child);
          }
        }
        return false;
      }
    }

    std::vector<Sampler *> ImproperCheckFactory::makeSamplers(
        std::list<StochasticNode *> const &nodes, Graph const &graph) const
    {
      for (StochasticNode *node : nodes) {
        if (has_improper_prior(node) && !has_data_below(node)) {
          throwNodeError(node, improper_uninformed_message +
                         improper_argument_text(node->parents()[0]->value(0)[0]));
        }
      }
      return std::vector<Sampler *>();
    }

    std::string ImproperCheckFactory::name() const
    {
      return improper_check_name;
    }

    ImproperCheckFactory *improper_check_factory()
    {
      static ImproperCheckFactory factory;
      return &factory;
    }

    void prepare_improper_check()
    {
      std::list<SamplerFactory *> &factories = Model::samplerFactories();
      auto check = std::find(factories.begin(), factories.end(),
                             static_cast<SamplerFactory *>(improper_check_factory()));
      if (check != factories.end() && check != factories.begin()) {
        factories.splice(factories.begin(), factories, check);
      }
    }
  }
}
