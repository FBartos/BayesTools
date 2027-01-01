<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Adaptation of the proposal rows

`add` averages local information over one window.

| | |
| --- | --- |
| Function | `bt::rows::Approximation::fit()` in [src/row_updates.h](../../src/row_updates.h) |
| Refers to | [`bt::rows::Approximation::excess()`](bt__rows__Approximation__excess.md) |
| Referred to by | [`bt::rows::Approximation::excess()`](bt__rows__Approximation__excess.md) |
| Name also occurs in | `.bridge_binding()`, `.bridge_declared_states()`, `.bridge_discrete_diagnostics()`, `.bridge_discrete_partition()`, `.bridge_inspect_declared_state()`, `.bridge_is_all_point_model()`, `.bridge_product_estimate()`, `.bridge_state_binding()`, `.chen_weight()`, `.configuration_laws()`, `.jags_physical_target()`, `.mark_improper()`, `.ordinate_model()`, `.require_fit()`, `.structured_projection()`, `bt_autoextend()`, `bt_autofit()`, `bt_bridge()`, `bt_drop_module_cache()`, `bt_effect_draws()`, `bt_extension_draws()`, `bt_formula_at()`, `bt_frozen()`, `bt_gaussian_inclusion()`, `bt_gaussian_ordinate()`, `bt_jags_target()`, `bt_model_space()`, `bt_project()`, `bt_refit()`, `bt_structured_draws()`, `bt_test()`, `src/budget_sweep.h`, `src/gaussian_joint.h`, `src/joint_gates.h`, `src/latent_rows.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the working quadratic

For the posterior in [`Approximation::excess()`](bt__rows__Approximation__excess.md) construct a concave
quadratic in each predictor. Match the mean slope at the mean
predictor, using the mean negative second derivative where possible.

## Derivation

**Step 1.** Divide `x_`, `first_` and `second_` by `count_` to obtain
$`\bar x_i,g_i,h_i`$ from `Conditional::slopes()`.

**Step 2.** `curvature` is $`C=\sum_i\max(h_i,0)`$ and `square` is
$`S=\sum_i g_i^2`$. Reduce the squared slopes together by
`scale` $`a=C/S`$ if $`S>C`$, otherwise use one.

**Step 3.** Bound the curvature below and solve $`k_i-w_i\bar x_i=g_i`$.

```math
w_i=\max(h_i,a g_i^2,10^{-8}),\qquad k_i=g_i+w_i\bar x_i.
```

## What must not change

The gain at the quadratic maximum is $`g_i^2/(2w_i)`$. It can
exceed one half when `scale` is below one. This fit shapes proposals
only. Freeze it after adaptation.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-maths-row-gates.R`
