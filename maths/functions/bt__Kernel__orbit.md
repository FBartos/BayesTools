<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Likelihood correction for a variance budget

Apply [`orbit_proposal()`](bt__orbit_proposal.md) at the current gate pattern.

| | |
| --- | --- |
| Function | `bt::Kernel::orbit()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::orbit_proposal()`](bt__orbit_proposal.md) |
| Referred to by | none |
| Name also occurs in | `.bind_samplers()`, `bt_sampler_program()`, `src/bt_sampler_plan.h`, `src/jags-console.cpp`, `src/orbit.h`, `src/samplers.cpp` |

## Model and estimand of the budget move

Given the gates, the root fraction has a Beta prior and amounts have
independent unit-rate Gamma priors. The posterior also includes every
child likelihood, even those reading individual amounts.

## Derivation

1. Pass `open` and `alpha` in graph order to [`orbit_proposal()`](bt__orbit_proposal.md).
   Its transformation and reverse step balance under the joint prior.
2. The remaining Metropolis ratio is $`L(y)/L(x)`$. Restore `x` on
   rejection. Count successful proposals and acceptances after adaptation.

## What must not change

An unchanged active variance does not imply an unchanged graph density.

## Decisions

None recorded

## Checks

* `tests/testthat/test-orbit.R`
