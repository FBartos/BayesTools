#ifndef BAYESTOOLS_MODE_JUMPS_H
#define BAYESTOOLS_MODE_JUMPS_H

#include "bt_sampler_plan.h"

#include <graph/Graph.h>
#include <sampler/Sampler.h>

#include <memory>

namespace bt {

// Runs 'first' and then proposes a state of the switches of a mixture of
// models together with new values of all its parameters.
jags::Sampler* follow_with_mode_jumps(std::unique_ptr<jags::Sampler> first, const JumpPlanData& plan,
                                      const jags::Graph& graph);

}  // namespace bt

#endif  // BAYESTOOLS_MODE_JUMPS_H
