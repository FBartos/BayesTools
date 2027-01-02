<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Graph density of active jump parameters

Evaluate the fitted factors at the installed endpoint.

| | |
| --- | --- |
| Function | `bt::ModeJumps::evaluate()` in [src/mode-jumps.cpp](../../src/mode-jumps.cpp) |
| Refers to | [`bt::ModeJumps::endpoint()`](bt__ModeJumps__endpoint.md), [`bt::ModeJumps::jacobian()`](bt__ModeJumps__jacobian.md) |
| Referred to by | [`bt::ModeJumps::endpoint()`](bt__ModeJumps__endpoint.md) |
| Name also occurs in | `.smooth_bind()`, `.transform_bind()`, `.transform_values()`, `bt_averaged_loglik()`, `bt_covariance_at()`, `bt_gaussian_inclusion()`, `bt_gaussian_ordinate()`, `bt_group_loglik()`, `bt_hypothesis()`, `bt_linear_probability()`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/jags-target.cpp`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_nodes.h`, `src/samplers.cpp` |

## Model and estimand of graph density of active jump parameters

Given the installed innovations, the required factors are the switch
probabilities, active priors and observed likelihood, in the unbounded
coordinates. Dormant priors integrate to one.

## Derivation

1. Sum the full log probabilities of every switch. For each active prior add
   [`ModeJumps::jacobian()`](bt__ModeJumps__jacobian.md) and save the transformed log prior for any half
   line.
2. Add every stochastic child log density, including its normalization.
   [`ModeJumps::endpoint()`](bt__ModeJumps__endpoint.md) supplies the separate innovation terms.

## What must not change

Constants differing between cells matter even when the active dimensions
differ.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R` and
`tests/testthat/test-clustered-jumps.R` and `maths/checks/jump-identities.py`
