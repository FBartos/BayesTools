<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior score of a group state

| | |
| --- | --- |
| Function | `bt::ReducedSampler::log_prior()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | [`bt::ReducedSampler::gate_steps()`](bt__ReducedSampler__gate_steps.md) |
| Name also occurs in | `.bridge_declared_states()`, `.bridge_discrete_diagnostics()`, `.bridge_discrete_partition()`, `.bridge_product_estimate()`, `.bridge_state_binding()`, `.bridge_validate_discrete()`, `src/reduced-sampler.cpp`, `src/row_updates.h` |

## Model and estimand of prior score of a group state

For a gate proposal, the prior weight includes every sampled coordinate other than
group innovations and all attached prior constraints.

## Derivation

1. Sum node log priors except `budget.effects`. Add stochastic child log factors
   other than the observed row likelihood.

## What must not change

The gate move supplies the likelihood and any innovation contribution separately.

## Decisions

None recorded

## Checks

`tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
