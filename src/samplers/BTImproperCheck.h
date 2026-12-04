#ifndef BTIMPROPERCHECK_H_
#define BTIMPROPERCHECK_H_

#include <sampler/SamplerFactory.h>

namespace jags {
  namespace BayesTools {

    // Sampler factory "BayesTools::ImproperCheck". It makes no sampler. When
    // JAGS chooses samplers, it refuses a node with an improper Jeffreys prior
    // (dbt_jeffreys_location, dbt_jeffreys_scale) that has no observed data
    // below it: its posterior is then improper. JAGS passes the factories
    // every unobserved node with observed descendants; an observed sampler
    // marker makes a node such a node without informing it, so the walk skips
    // markers. A node without any observed descendant is forward-sampled by
    // JAGS instead, which the Jeffreys distributions refuse
    // (src/distributions/DBTJeffreys.cc).
    class ImproperCheckFactory : public SamplerFactory
    {
    public:
      std::vector<Sampler *> makeSamplers(std::list<StochasticNode *> const &nodes,
                                          Graph const &graph) const override;
      std::string name() const override;
    };

    // Process-lifetime instance; the module never deletes it.
    ImproperCheckFactory *improper_check_factory();

    // Moves the factory to the front of JAGS's sampler factories, so that it
    // sees every node before another factory claims one; called before
    // compilation (a module loaded later puts its factories in front).
    void prepare_improper_check();

    // The fixed message of the refusal; R recognizes it (R/priors-improper.R).
    extern char const *const improper_uninformed_message;
  }
}

#endif
