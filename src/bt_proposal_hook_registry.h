#ifndef BAYESTOOLS_PROPOSAL_HOOK_REGISTRY_H
#define BAYESTOOLS_PROPOSAL_HOOK_REGISTRY_H

#include <BayesTools_api.h>

#include <memory>
#include <shared_mutex>
#include <string>

namespace bt {

struct ProposalHookEntry {
  std::shared_mutex call_mtx;
  bool active = true;
  bt_proposal_hook_v2 hook{};
};

using ProposalHookPtr = std::shared_ptr<ProposalHookEntry>;

ProposalHookPtr lookup_proposal_hook(const std::string& dist_name);

}  // namespace bt

#endif  // BAYESTOOLS_PROPOSAL_HOOK_REGISTRY_H
