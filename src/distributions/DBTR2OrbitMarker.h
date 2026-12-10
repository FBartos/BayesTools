#ifndef DBTR2ORBITMARKER_H_
#define DBTR2ORBITMARKER_H_

#include <distribution/VectorDist.h>

namespace jags {
  namespace BayesTools {

    // The declaration of the orbit sampler of the full-model R-squared of a
    // budget core under gate_action = "remove" (src/samplers/BTR2Orbit.h), an
    // observed marker with a degenerate distribution at zero:
    //   BayesTools_orbit_<k> ~ dbt_r2_orbit(<r>, <eta>[1:U], c(<open_1>, ...),
    //                                       c(<a>, <b>), c(<alpha_1>, ...), <k>)
    // naming the full-model total r ~ dbeta(a, b), the Gamma coordinates
    // eta_u ~ dgamma(alpha_u, 1) of all U >= 2 units, each unit's effective
    // open flag (a node or the constant 0 or 1), the Beta parameters, the
    // shapes and the declaration's id. The log density is 0 at the value 0 and
    // minus infinity elsewhere and never reads the parameters, so the marker
    // adds nothing to any full conditional, deviance or log-likelihood.
    class DBTR2OrbitMarker : public VectorDist
    {
    public:
      DBTR2OrbitMarker();
      double logDensity(double const *x, PDFType type,
                        std::vector<double const *> const &parameters,
                        std::vector<unsigned long> const &lengths) const override;
      void randomSample(double *x, std::vector<double const *> const &parameters,
                        std::vector<unsigned long> const &lengths, RNG *rng) const override;
      void support(double *lower, double *upper, std::vector<double const *> const &parameters,
                   std::vector<unsigned long> const &lengths) const override;
      bool checkParameterLength(std::vector<unsigned long> const &lengths) const override;
      bool checkParameterValue(std::vector<double const *> const &parameters,
                               std::vector<unsigned long> const &lengths) const override;
      unsigned long length(std::vector<unsigned long> const &lengths) const override;
      bool checkParameterDiscrete(std::vector<bool> const &mask) const override;
      bool isDiscreteValued(std::vector<bool> const &mask) const override;
      bool isSupportFixed(std::vector<bool> const &fixmask) const override;
    };

    extern char const *const r2_orbit_marker_name;
  }
}

#endif
