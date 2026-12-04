#include "DBTJeffreys.h"

#include <cmath>
#include <cstdio>
#include <string>
#include <util/nainf.h>
#include <module/ModuleError.h>

namespace jags {
  namespace BayesTools {

    namespace {
      // JAGS draws from a prior only to initialize a node without a supplied
      // value and to forward-sample a node without data below it.
      char const *const improper_sample_message =
        "The prior is improper and cannot be sampled. Supply an initial value "
        "for this node in every chain, and keep data that depend on it in the "
        "model; a node without data below it is forward-sampled.";
    }

    std::string improper_argument_text(double argument)
    {
      char buffer[64];
      std::snprintf(buffer, sizeof buffer, " (argument %.17g)", argument);
      return buffer;
    }

    DBTJeffreysLocation::DBTJeffreysLocation() : ScalarDist("dbt_jeffreys_location", 1, DIST_UNBOUNDED)
    {
    }

    bool DBTJeffreysLocation::checkParameterValue(std::vector<double const *> const &par) const
    {
      return std::isfinite(*par[0]);
    }

    bool DBTJeffreysLocation::checkParameterDiscrete(std::vector<bool> const &mask) const
    {
      return true;
    }

    bool DBTJeffreysLocation::isDiscreteValued(std::vector<bool> const &mask) const
    {
      return false;
    }

    double DBTJeffreysLocation::logDensity(double x, PDFType type,
                                           std::vector<double const *> const &par,
                                           double const *lower, double const *upper) const
    {
      return std::isfinite(x) ? 0.0 : JAGS_NEGINF;
    }

    double DBTJeffreysLocation::randomSample(std::vector<double const *> const &par,
                                             double const *lower, double const *upper,
                                             RNG *rng) const
    {
      throwDistError(this, improper_sample_message + improper_argument_text(*par[0]));
    }

    bool DBTJeffreysLocation::canBound() const
    {
      return false;
    }

    DBTJeffreysScale::DBTJeffreysScale() : ScalarDist("dbt_jeffreys_scale", 1, DIST_POSITIVE)
    {
    }

    bool DBTJeffreysScale::checkParameterValue(std::vector<double const *> const &par) const
    {
      return std::isfinite(*par[0]);
    }

    bool DBTJeffreysScale::checkParameterDiscrete(std::vector<bool> const &mask) const
    {
      return true;
    }

    bool DBTJeffreysScale::isDiscreteValued(std::vector<bool> const &mask) const
    {
      return false;
    }

    double DBTJeffreysScale::logDensity(double x, PDFType type,
                                        std::vector<double const *> const &par,
                                        double const *lower, double const *upper) const
    {
      return x > 0.0 && std::isfinite(x) ? -std::log(x) : JAGS_NEGINF;
    }

    double DBTJeffreysScale::randomSample(std::vector<double const *> const &par,
                                          double const *lower, double const *upper,
                                          RNG *rng) const
    {
      throwDistError(this, improper_sample_message + improper_argument_text(*par[0]));
    }

    bool DBTJeffreysScale::canBound() const
    {
      return false;
    }
  }
}
