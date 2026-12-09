#ifndef BTR2ORBITREPORT_H_
#define BTR2ORBITREPORT_H_

// The record of the orbit sampler (BTR2Orbit.h) that R reads
// (r-r2-orbit.cc), in standard types only, so that the R entries compile
// apart from the JAGS math library's headers.

#include <string>
#include <vector>

namespace jags {
  namespace BayesTools {

    // One entry per declaration id of a compile generation: the factory's
    // decision and the counters of its owner (proposals, acceptances,
    // skipped states, ...).
    struct R2OrbitReport {
      std::vector<int> id, units, claimed;
      std::vector<std::string> status, reason, embedded;
      std::vector<std::string> count_names;
      std::vector<std::vector<double> > counts;
    };

    // Starts a compile generation (before a model is compiled) and returns
    // it; drops the entries of models that are gone.
    int r2_orbit_reset();
    // The decisions and the counters of a generation since the last report
    // that cleared them.
    R2OrbitReport r2_orbit_report(int generation, bool clear);
  }
}

#endif
