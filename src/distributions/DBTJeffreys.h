#ifndef DBTJEFFREYS_H_
#define DBTJEFFREYS_H_

#include <distribution/ScalarDist.h>

#include <string>

namespace jags {
  namespace BayesTools {

    // Improper Jeffreys priors: the flat density p(x) = 1 on the real line
    // (dbt_jeffreys_location) and p(x) = 1 / x on the positive half-line
    // (dbt_jeffreys_scale). Both log densities are unnormalized. The single
    // argument is a dummy that JAGS requires of every distribution; any finite
    // value is accepted and ignored. They have no random draws, so a node with
    // either prior needs a supplied initial value and data below it.
    class DBTJeffreysLocation : public ScalarDist
    {
    public:
      DBTJeffreysLocation();
      double logDensity(double x, PDFType type,
                        std::vector<double const *> const &parameters,
                        double const *lower, double const *upper) const override;
      double randomSample(std::vector<double const *> const &parameters,
                          double const *lower, double const *upper,
                          RNG *rng) const override;
      bool checkParameterValue(std::vector<double const *> const &parameters) const override;
      bool checkParameterDiscrete(std::vector<bool> const &mask) const override;
      bool isDiscreteValued(std::vector<bool> const &mask) const override;
      bool canBound() const override;
    };

    class DBTJeffreysScale : public ScalarDist
    {
    public:
      DBTJeffreysScale();
      double logDensity(double x, PDFType type,
                        std::vector<double const *> const &parameters,
                        double const *lower, double const *upper) const override;
      double randomSample(std::vector<double const *> const &parameters,
                          double const *lower, double const *upper,
                          RNG *rng) const override;
      bool checkParameterValue(std::vector<double const *> const &parameters) const override;
      bool checkParameterDiscrete(std::vector<bool> const &mask) const override;
      bool isDiscreteValued(std::vector<bool> const &mask) const override;
      bool canBound() const override;
    };

    // " (argument <value>)": the argument of a Jeffreys node in its refusals.
    // JAGS_fit() writes the position of the prior in its prior list there, so
    // that R names the parameter whatever names JAGS gives the node.
    std::string improper_argument_text(double argument);
  }
}

#endif
