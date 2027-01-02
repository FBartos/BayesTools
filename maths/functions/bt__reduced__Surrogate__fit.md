<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Quadratic proposal and likelihood correction

The joint sampler uses this fit for discrete [`bt_latent_gaussian()`](bt_latent_gaussian.md) rows.

| | |
| --- | --- |
| Function | `bt::reduced::Surrogate::fit()` in [src/latent_rows.h](../../src/latent_rows.h) |
| Refers to | [`bt::reduced::row_log_likelihood()`](bt__reduced__row_log_likelihood.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md) |
| Referred to by | none |
| Name also occurs in | `.bridge_binding()`, `.bridge_declared_states()`, `.bridge_discrete_diagnostics()`, `.bridge_discrete_partition()`, `.bridge_inspect_declared_state()`, `.bridge_is_all_point_model()`, `.bridge_product_estimate()`, `.bridge_state_binding()`, `.chen_weight()`, `.configuration_laws()`, `.jags_physical_target()`, `.mark_improper()`, `.ordinate_model()`, `.require_fit()`, `.structured_projection()`, `bt_autoextend()`, `bt_autofit()`, `bt_bridge()`, `bt_drop_module_cache()`, `bt_effect_draws()`, `bt_extension_draws()`, `bt_formula_at()`, `bt_frozen()`, `bt_gaussian_inclusion()`, `bt_gaussian_ordinate()`, `bt_jags_target()`, `bt_model_space()`, `bt_project()`, `bt_refit()`, `bt_structured_draws()`, `bt_test()`, `src/budget_sweep.h`, `src/gaussian_joint.h`, `src/joint_gates.h`, `src/latent_rows.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the proposal correction

The posterior uses the true conditional likelihood
$`\exp[\sum_i\ell_i(x_i)]`$ of [`bt::reduced::row_log_likelihood()`](bt__reduced__row_log_likelihood.md).
A proposal reversible for the same prior times
$`\exp[\sum_i q_i(x_i)]`$, $`q_i(x)=k_i x-w_i x^2/2`$,
needs the log correction $`D(x')-D(x)`$ with
$`D(x)=\sum_i[\ell_i(x_i)-q_i(x_i)]`$. This is the change in `excess`.

## Derivation

**Step 1.** Under a normal reference for one predictor with mean $`m`$
and variance $`v`$, regress the log likelihood on a constant,
$`x-m`$ and $`(x-m)^2-v`$. Integration by parts gives
$`E[(x-m)\ell]=vE[\ell']`$ and
$`E[((x-m)^2-v)\ell]=v^2E[\ell'']`$.
The basis variances are $`v,2v^2`$, giving
$`k-wm=E[\ell']`$ and $`w=-E[\ell'']`$.

**Step 2.** `add` accumulates window means after division by `count_`:
predictor $`m`$, score $`g`$, information $`h`$ and gap
$`d=\overline{\sup\ell-\ell(x)}`$. The gain to the quadratic
maximum is $`g^2/(2w)`$. For $`d>0`$ limit it to $`d`$:

```math
w=\max(h,g^2/(2d)),\qquad k=g+wm.
```

Otherwise use $`w=h`$. `information` caps the ratio of summed
observed to complete information at one before the curvature adjustment.

**Step 3.** Detailed balance for the proposal cancels its prior and quadratic
factors in the Metropolis ratio, leaving the difference of `excess`.

## What must not change

Only the proposal uses the fitted curvature. Correct with the original
row law at the same shape on both sides.

## Decisions

None recorded

## Checks

* `tests/testthat/test-latent-sampler.R`
