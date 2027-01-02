<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Likelihood of a single predictor

`Conditional` holds the other parameters of [`bt_rows()`](bt_rows.md) fixed.

| | |
| --- | --- |
| Function | `bt::rows::Conditional::sum()` in [src/row_updates.h](../../src/row_updates.h) |
| Refers to | [`bt::rows::Data::gather()`](bt__rows__Data__gather.md), [`bt::rows::log_density()`](bt__rows__log_density.md), [`bt_rows()`](bt_rows.md) |
| Referred to by | [`bt::rows::Approximation::excess()`](bt__rows__Approximation__excess.md), [`bt::rows::Effects::log_prior()`](bt__rows__Effects__log_prior.md), [`bt::rows::Effects::propose()`](bt__rows__Effects__propose.md), [`bt::rows::Effects::update()`](bt__rows__Effects__update.md) |
| Name also occurs in | `.absorb_shares()`, `.allocation_ends()`, `.beta_quad_nodes()`, `.between_mean_variance()`, `.bind_fit()`, `.bridge_balance()`, `.bridge_declared_states()`, `.bridge_discrete_diagnostics()`, `.bridge_product_estimate()`, `.bridge_space()`, `.bridge_standardize()`, `.bridge_validate_discrete()`, `.bt_curve_quantiles()`, `.bt_weighted_quantiles()`, `.budget_density_at_zero()`, `.budget_factor()`, `.budget_factor_orders()`, `.budget_law_evaluate()`, `.budget_partition()`, `.budget_probability()`, `.budget_range()`, `.budget_share_density()`, `.budget_simulation()`, `.check_draws()`, `.check_gaussian_parts()`, `.chen_weight()`, `.coefficient_at_zero()`, `.compile_model()`, `.conditional_priors()`, `.configuration_laws()`, `.convolve_pair()`, `.count_models()`, `.covariance_form()`, `.derived_at()`, `.design_moments()`, `.dilution_weight()`, `.draw_condition()`, `.draw_normalize()`, `.effect_plan()`, `.evidence_error_pct()`, `.gate_log_prior()`, `.gate_pattern_mass()`, `.gate_states()`, `.gauss_rule()`, `.gaussian_code()`, `.gaussian_values()`, `.irwin_hall_cdf()`, `.kernel_log_density()`, `.lattice_average()`, `.likelihood_draws()`, `.linear_states()`, `.long_run_variance()`, `.mixture_logsum()`, `.moment_inputs()`, `.ordered_affine_beta_prob()`, `.ordered_allocation()`, `.ordered_dirichlet3_product_prob()`, `.ordered_eval_component()`, `.ordered_inv_abs_moment()`, `.ordered_irwin_hall_product_prob()`, `.ordered_normal_mixture_prob()`, `.ordered_product_s_density()`, `.ordered_scaled_beta_prob()`, `.ordered_simplex_nodes()`, `.ordered_smooth_t_prob()`, `.ordered_sum_law()`, `.ordinate_precision()`, `.ordinate_subset()`, `.prior_draws()`, `.r2_balanced_moment()`, `.r2_basis()`, `.r2_contrast()`, `.r2_moment()`, `.r2_open_shapes()`, `.r_shift()`, `.realized_share_density()`, `.realized_total_density()`, `.reduce_linear_component()`, `.region_expression()`, `.removed_density()`, `.resolve_variance_law()`, `.rows_code()`, `.simulate_budget_contrast()`, `.stratified_rng()`, `.structured_bridge()`, `.structured_plan()`, `.structured_side()`, `.structured_simulation()`, `.sum_ends()`, `.symmetric_law()`, `.test_partition()`, `.test_piece()`, `.transform_bind()`, `.transform_values()`, `.valid_weights()`, `.variance_law()`, `bt_add_constants()`, `bt_chain_stats()`, `bt_coefficients()`, `bt_covariance()`, `bt_density_ratio()`, `bt_derived_law()`, `bt_draws()`, `bt_effect_probability()`, `bt_gate_draws()`, `bt_gate_inclusion()`, `bt_gate_prior()`, `bt_gate_sum()`, `bt_gaussian()`, `bt_gaussian_sampler()`, `bt_mean_mcse()`, `bt_mixture()`, `bt_model_weights()`, `bt_ordinate()`, `bt_partition_cells()`, `bt_prepare_plot.bt_law()`, `bt_program()`, `bt_program_law()`, `bt_r2_average()`, `bt_r2_budget()`, `bt_r2_law()`, `bt_r2_orbit()`, `bt_random_coefficients()`, `bt_random_law()`, `bt_random_shares()`, `bt_resolve_ycap()`, `bt_rng()`, `bt_spike_gate()`, `bt_test()`, `bt_total_budget_density()`, `bt_total_budget_draws()`, `post_prob.bt_bridge_result()`, `prior()`, `random_variance_allocation()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_allocation_conv.h`, `src/bt_bridge_core.h`, `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-moves.cpp`, `src/gate-dilution.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/jags-target.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/nested_intercepts.h`, `src/normal_sweep.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_families.h`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp`, `src/vector_math.h` |

## Model and estimand of a predictor log likelihood

At candidate predictor `x` return the sum of the row log densities
up to terms constant in `x`. For ordinary links replace column `j_`
of `eta_` row by row in [`bt::rows::log_density()`](bt__rows__log_density.md). With `average`
the Gaussian scale predictor changes all variances together.

## Derivation

**Step 1.** Use [`bt::rows::Data::gather()`](bt__rows__Data__gather.md) with average $`s`$, size $`d_i`$
and residual $`r_i`$. Set `weight_` $`N=\sum_i d_i`$ and
`square_` $`a_i=d_i r_i^2/s^2`$. `Totals` stores `value`,
`spread` and `square` respectively.

```math
B=-\sum_i x_i,\quad S=\sum_i d_i e^{2x_i},\quad Q=\sum_i a_i e^{-2x_i}.
```

**Step 2.** Substitution of $`\sigma_i=s e^{x_i}/\sqrt{S/N}`$ into the
Gaussian log density gives the following after dropping
$`\sum_i\log(d_i/(2\pi))/2-n\log s`$.

```math
\ell(x)=B+\tfrac n2\log(S/N)-SQ/(2N).
```

**Step 3.** `change` uses `by` for increments from `at`. The log increment
uses $`\log(1+\Delta S/S)`$ and the product increment uses
$`\Delta S(Q+\Delta Q)+S\Delta Q`$.

**Step 4.** Only for proposals, freeze `gain_` at $`G=S/N`$ (`center`) or
maximize $`n\log G-GQ`$ in $`G`$ (`maximize` gives $`n/Q`$
with a floor on the denominator). Then the row term is
$`-x_i-q_i/2`$, $`q_i=Ga_i e^{-2x_i}`$. `slopes` returns
$`(q_i-1,2q_i)`$, the slope and negative second derivative.
For ordinary links it uses central differences.

## What must not change

For normalized scales use the row count in the log term. Recompute
the joint change even for one group. A common shift cancels.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-maths-row-gates.R`
