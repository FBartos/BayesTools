#ifndef BAYESTOOLS_EFFECT_MOVES_H
#define BAYESTOOLS_EFFECT_MOVES_H

#include "bt_sampler_plan.h"

#include <graph/Graph.h>
#include <rng/RNG.h>
#include <sampler/Sampler.h>

#include <memory>
#include <vector>

namespace bt {

// Runs 'first' and then moves the fixed effects, the variance components and
// the covariance parameters of sampled random effects along directions that
// leave the likelihood unchanged.
jags::Sampler* follow_with_effect_moves(std::unique_ptr<jags::Sampler> first, const EffectPlanData& plan,
                                        const jags::Graph& graph);

}  // namespace bt

#endif  // BAYESTOOLS_EFFECT_MOVES_H
