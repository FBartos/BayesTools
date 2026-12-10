#include "DBTR2OrbitMarker.h"

#include <BayesTools/sampler_declarations.h>

#include <util/nainf.h>

namespace jags {
  namespace BayesTools {

    char const *const r2_orbit_marker_name = sampler_declarations::r2_orbit_marker_name();

    DBTR2OrbitMarker::DBTR2OrbitMarker()
      : VectorDist(r2_orbit_marker_name, 6)
    {
    }

    double DBTR2OrbitMarker::logDensity(double const *x, PDFType type,
                                        std::vector<double const *> const &parameters,
                                        std::vector<unsigned long> const &lengths) const
    {
      return x[0] == 0.0 ? 0.0 : JAGS_NEGINF;
    }

    void DBTR2OrbitMarker::randomSample(double *x, std::vector<double const *> const &parameters,
                                        std::vector<unsigned long> const &lengths, RNG *rng) const
    {
      x[0] = 0.0;
    }

    void DBTR2OrbitMarker::support(double *lower, double *upper,
                                   std::vector<double const *> const &parameters,
                                   std::vector<unsigned long> const &lengths) const
    {
      lower[0] = 0.0;
      upper[0] = 0.0;
    }

    // r scalar, U >= 2 coordinates, U open flags, (a, b), U shapes, a scalar id.
    bool DBTR2OrbitMarker::checkParameterLength(std::vector<unsigned long> const &lengths) const
    {
      return lengths.size() == 6 && lengths[0] == 1 && lengths[1] >= 2 && lengths[2] == lengths[1] &&
        lengths[3] == 2 && lengths[4] == lengths[1] && lengths[5] == 1;
    }

    bool DBTR2OrbitMarker::checkParameterValue(std::vector<double const *> const &parameters,
                                               std::vector<unsigned long> const &lengths) const
    {
      return true;
    }

    unsigned long DBTR2OrbitMarker::length(std::vector<unsigned long> const &lengths) const
    {
      return 1;
    }

    bool DBTR2OrbitMarker::checkParameterDiscrete(std::vector<bool> const &mask) const
    {
      return true;
    }

    bool DBTR2OrbitMarker::isDiscreteValued(std::vector<bool> const &mask) const
    {
      return true;
    }

    bool DBTR2OrbitMarker::isSupportFixed(std::vector<bool> const &fixmask) const
    {
      return true;
    }
  }
}
