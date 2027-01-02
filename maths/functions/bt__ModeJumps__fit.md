<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Normal approximation within a cell

Prepare one independence proposal at deterministic starting values.

| | |
| --- | --- |
| Function | `bt::ModeJumps::fit()` in [src/mode-jumps.cpp](../../src/mode-jumps.cpp) |
| Refers to | none |
| Referred to by | [`bt::ModeJumps::build()`](bt__ModeJumps__build.md) |
| Name also occurs in | `.bridge_binding()`, `.bridge_declared_states()`, `.bridge_discrete_diagnostics()`, `.bridge_discrete_partition()`, `.bridge_inspect_declared_state()`, `.bridge_is_all_point_model()`, `.bridge_product_estimate()`, `.bridge_state_binding()`, `.chen_weight()`, `.configuration_laws()`, `.jags_physical_target()`, `.mark_improper()`, `.ordinate_model()`, `.require_fit()`, `.structured_projection()`, `bt_autoextend()`, `bt_autofit()`, `bt_bridge()`, `bt_drop_module_cache()`, `bt_effect_draws()`, `bt_extension_draws()`, `bt_formula_at()`, `bt_frozen()`, `bt_gaussian_inclusion()`, `bt_gaussian_ordinate()`, `bt_jags_target()`, `bt_model_space()`, `bt_project()`, `bt_refit()`, `bt_structured_draws()`, `bt_test()`, `src/budget_sweep.h`, `src/gaussian_joint.h`, `src/joint_gates.h`, `src/latent_rows.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of normal approximation within a cell

For fixed switches, let $`f`$ be the log target on the active chart. With
innovations use their Laplace integral, the joint density at the conditional
center divided by the height of its normal approximation.

## Derivation

1. Use central differences of `density` with widths `h` to estimate
   `gradient` and negative Hessian `H`. A mixed entry uses four corners with
   signs given by the product of offsets.
2. If necessary add a diagonal penalty to factor a positive precision. Solve
   for the Newton step and shorten it until the score improves or the search
   ends.
3. At the last factored point the integral of the centered quadratic
   approximation is $`\exp(f(u))(2\pi)^{p/2}|H|^{-1/2}`$ using the factored
   precision. Thus `log_weight` is `current` minus `constant`. With no
   coordinates the weight uses only the endpoint.

## What must not change

Penalties and iteration limits affect the proposal. They never enter the
graph density.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R` and
`tests/testthat/test-clustered-jumps.R`
