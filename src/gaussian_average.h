#ifndef BAYESTOOLS_GAUSSIAN_AVERAGE_H
#define BAYESTOOLS_GAUSSIAN_AVERAGE_H

#include "bt_sampler_plan.h"
#include <sampler/Sampler.h>

namespace bt {

// Run the existing sampler, then a partially collapsed update of the
// Gaussian branches of a mixture with sampled random effects.
jags::Sampler* follow_with_gaussian_average(std::unique_ptr<jags::Sampler> first, const AveragePlan& plan,
                                             const jags::Graph& graph);

}  // namespace bt

#endif  // BAYESTOOLS_GAUSSIAN_AVERAGE_H
