#ifndef BAYESTOOLS_SAMPLER_RUNTIME_H
#define BAYESTOOLS_SAMPLER_RUNTIME_H

#include "bt_sampler_plan.h"

#include <model/Model.h>
#include <sampler/Sampler.h>
#include <sampler/SamplerFactory.h>

#include <list>
#include <memory>
#include <vector>

namespace bt {

struct Record {
  int id = 0;
  SamplerMethod method = SamplerMethod::kGated;
  int chain = 0;
  int dimension = 0;
  int warm = 0;
  int warmAccepted = 0;
  int proposed = 0;
  int accepted = 0;
  bool exchange = false;
  int simulated = 0;
  int simulatedAccepted = 0;
  int redraws = 0;
  int exact = 0;
  bool fallback = false;
  int levels = 0;
  bool prior_only = false;
  std::vector<double> prior_probs;
  std::vector<double> probability;

  Record(int site_id, SamplerMethod m, int c, int d)
      : id(site_id), method(m), chain(c + 1), dimension(d) {}
};

using RecordPtr = std::shared_ptr<Record>;

jags::Sampler* make_reduced_sampler(jags::GraphView* view, ResolvedGroup group, const jags::Graph& graph,
                                   const std::shared_ptr<std::vector<RecordPtr>>& collector);

// Lifecycle-scoped sampler factory installed strictly around console.initialize().
// Consumes the bound ResolvedPlan once and removes itself unconditionally on exit.
class ScopedPlanFactory final : public jags::SamplerFactory {
  ResolvedPlan plan_;
  std::shared_ptr<std::vector<RecordPtr>> collector_;
  unsigned int nchain_ = 1;
  bool consumed_ = false;
  bool has_informative_groups_ = false;
  bool installed_ = false;

public:
  ScopedPlanFactory(ResolvedPlan plan,
                    std::shared_ptr<std::vector<RecordPtr>> collector,
                    unsigned int nchain);
  ~ScopedPlanFactory() override;

  ScopedPlanFactory(const ScopedPlanFactory&) = delete;
  ScopedPlanFactory& operator=(const ScopedPlanFactory&) = delete;

  std::string name() const override { return "BayesTools::Declarations"; }
  std::vector<jags::Sampler*> makeSamplers(std::list<jags::StochasticNode*> const& nodes,
                                           jags::Graph const& graph) const override;

  void emit_prior_only_records();
  void verify_complete() const;
};

}  // namespace bt

#endif  // BAYESTOOLS_SAMPLER_RUNTIME_H
