<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditionally Gaussian coefficient block

| | |
| --- | --- |
| Function | `bt::ReducedSampler::coefficients()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::budget::conditional()`](bt__budget__conditional.md), [`bt::budget::log_parts()`](bt__budget__log_parts.md), [`bt::normal::Sweep::run()`](bt__normal__Sweep__run.md), [`bt_gaussian_sampler()`](bt_gaussian_sampler.md) |
| Referred to by | none |
| Name also occurs in | `.configuration_laws()`, `.gated_multiplier()`, `.gaussian_code()`, `.gaussian_values()`, `.ordinate_multipliers()`, `.rows_code()`, `.sampler_budget()`, `.sampler_multipliers()`, `bt_explained_variance()`, `bt_formula_at()`, `bt_gaussian_effects()`, `bt_gaussian_inclusion()`, `bt_gaussian_loglik()`, `bt_gaussian_ordinate()`, `bt_gaussian_sampler()`, `bt_r2_sampler()`, `bt_structured_draws()`, `random_monitor()`, `src/bt_allocation_conv.h`, `src/bt_covariance_factors.h`, `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/jags-console.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/nested_intercepts.h`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of conditionally Gaussian coefficient block

At given remaining coefficients, loadings and residual scale, update the normal
block of [`bt_gaussian_sampler()`](bt_gaussian_sampler.md) under its gate and scale priors and the reduced
Gaussian likelihood.

## Derivation

1. `open_cells` and `open_table` synchronize the gate pattern. For redistribution
   add the log density difference from [`log_parts()`](bt__budget__log_parts.md) between active and inactive
   assignments. For swaps use the two table cells with the other gates held fixed.
2. A private scale uses its transformed prior. A cell uses [`budget::conditional()`](bt__budget__conditional.md)
   in its log SD or `refresh_half()` when inactive. For a common change $`u`$
   multiply each associated variance by $`e^{2u}`$ and score all parts
   together.
3. [`normal::Sweep::run()`](bt__normal__Sweep__run.md) integrates the active coefficients for its scale
   and gate decisions, reversing marginal steps when requested, then restores
   coefficients by a conditional Gaussian draw. Transfer the resulting flags and
   scales back to `now`.

## What must not change

A shared multiplier changes every owned variance. Keep the table probabilities and
the allocation change in the odds.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
