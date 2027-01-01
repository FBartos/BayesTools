#ifndef BAYESTOOLS_EFFECT_MOVES_H
#define BAYESTOOLS_EFFECT_MOVES_H

#include "bt_sampler_plan.h"
#include "bt_sampler_runtime.h"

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

// The view of a group, whose improper prior of an SD can depend on the other
// parameters of the group.
jags::GraphView* group_view(const std::vector<jags::StochasticNode*>& nodes, const std::vector<jags::StochasticNode*>& spreads,
                            const jags::Graph& graph);

// Slices the logarithm of every variance at the ends of a tree of shares, given
// all other variances, and one of the original parameters per iteration.
jags::Sampler* make_component_sampler(const ResolvedGroup& group, const jags::Graph& graph, unsigned int nchain,
                                      const std::shared_ptr<std::vector<RecordPtr>>& collector);

}  // namespace bt

#endif  // BAYESTOOLS_EFFECT_MOVES_H
