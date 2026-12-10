#ifndef BTR2ORBIT_H_
#define BTR2ORBIT_H_

#include <sampler/SamplerFactory.h>

namespace jags {
  namespace BayesTools {

    // Sampler "BayesTools::R2Orbit" for a budget core under gate_action =
    // "remove" declared by
    //   BayesTools_orbit_<k> ~ dbt_r2_orbit(r, eta[1:U], c(open), c(a, b), c(alpha), k)
    // (src/distributions/DBTR2OrbitMarker.h; emitted by the rule "r2_orbit"
    // of sampler_policy = "default"). A composite: it claims r, every eta of
    // the core and any node in a declared factor slice block with one of
    // them, embeds the samplers that the factories after it make for those
    // nodes, and in each update runs them first and then one orbit move of
    // the core given its gate state, holding (W_o, p_O) fixed, the quantities
    // through which every model BayesTools writes reads (r, eta):
    //   - open and closed units: E' ~ Gamma(A, 1), S' from p(S | W_o) (an
    //     exact draw when a = A, slice steps otherwise; BTR2OrbitKernel.h),
    //     q_C' ~ Dirichlet(alpha_C), eta_O' = p_O E' S',
    //     eta_C' = q_C' E' (1 - S'), r' = W_o / (S' + W_o);
    //   - no unit open: (r', eta') from their prior;
    //   - every unit open: r kept, eta' = eta E' / E.
    // Each proposal is reversible with respect to the prior of (r, eta), and
    // is accepted with probability min(1, L' / L), L the product of the
    // densities of the stochastic children of r and eta (markers excepted).
    // A state or a proposal outside the move's set is skipped or rejected by
    // the same test. The factory declines a declaration whose nodes are not an
    // untruncated dbeta with fixed parameters and dgamma(shape, 1) with fixed
    // shapes matching the declaration, records why, and leaves the nodes to
    // the other factories.
    class R2OrbitFactory : public SamplerFactory
    {
    public:
      std::vector<Sampler *> makeSamplers(std::list<StochasticNode *> const &nodes,
                                          Graph const &graph) const;
      std::string name() const;
    };

    // Process-lifetime instance; the module never deletes it.
    R2OrbitFactory *r2_orbit_factory();
  }
}

#endif
