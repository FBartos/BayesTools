<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Fitting the working likelihood

| | |
| --- | --- |
| Function | `bt::ReducedSampler::Approximation::fit()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.bridge_binding()`, `.bridge_declared_states()`, `.bridge_discrete_diagnostics()`, `.bridge_discrete_partition()`, `.bridge_inspect_declared_state()`, `.bridge_is_all_point_model()`, `.bridge_product_estimate()`, `.bridge_state_binding()`, `.chen_weight()`, `.configuration_laws()`, `.jags_physical_target()`, `.mark_improper()`, `.ordinate_model()`, `.require_fit()`, `.structured_projection()`, `bt_autoextend()`, `bt_autofit()`, `bt_bridge()`, `bt_drop_module_cache()`, `bt_effect_draws()`, `bt_extension_draws()`, `bt_formula_at()`, `bt_frozen()`, `bt_gaussian_inclusion()`, `bt_gaussian_ordinate()`, `bt_jags_target()`, `bt_model_space()`, `bt_project()`, `bt_refit()`, `bt_structured_draws()`, `bt_test()`, `src/budget_sweep.h`, `src/gaussian_joint.h`, `src/joint_gates.h`, `src/latent_rows.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of fitting the working likelihood

For fixed rows, estimate a quadratic proposal from one window of adaptation. Its
acceptance rate helps choose the frequency of corrected proposals.

## Derivation

1. Record the window length and fit `surrogate`. Once `tried` reaches ten, average
   the conditional acceptance probabilities accumulated in `accepted`.
2. Reset only those counters so shorter windows still contribute decisions.

## What must not change

The working fit cannot replace the observed likelihood in the correction.

## Decisions

None recorded

## Checks

`tests/testthat/test-latent-sampler.R` and `tests/testthat/test-latent-rows.R`.
