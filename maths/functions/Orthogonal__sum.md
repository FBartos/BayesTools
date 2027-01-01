<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Log determinant contributed by a group of terms

Computes the unpowered log weight for [`bt_gate_dilution()`](bt_gate_dilution.md) in R.

| | |
| --- | --- |
| Function | `Orthogonal::sum()` in [src/gate-dilution.cpp](../../src/gate-dilution.cpp) |
| Refers to | [`bt_gate_dilution()`](bt_gate_dilution.md) |
| Referred to by | none |
<<<<<<< HEAD
| Name also occurs in | `.absorb_shares()`, `.beta_quad_nodes()`, `.between_mean_variance()`, `.bind_fit()`, `.bridge_balance()`, `.bridge_declared_states()`, `.bridge_discrete_diagnostics()`, `.bridge_product_estimate()`, `.bridge_space()`, `.bridge_standardize()`, `.bridge_validate_discrete()`, `.bt_curve_quantiles()`, `.bt_weighted_quantiles()`, `.budget_density_at_zero()`, `.budget_factor()`, `.budget_factor_orders()`, `.budget_law_evaluate()`, `.budget_partition()`, `.budget_probability()`, `.budget_range()`, `.budget_share_density()`, `.budget_simulation()`, `.check_draws()`, `.check_gaussian_parts()`, `.chen_weight()`, `.coefficient_at_zero()`, `.compile_model()`, `.conditional_priors()`, `.configuration_laws()`, `.convolve_pair()`, `.count_models()`, `.design_moments()`, `.dilution_weight()`, `.draw_condition()`, `.draw_normalize()`, `.effect_plan()`, `.evidence_error_pct()`, `.gate_log_prior()`, `.gate_pattern_mass()`, `.gauss_rule()`, `.gaussian_code()`, `.gaussian_values()`, `.irwin_hall_cdf()`, `.kernel_log_density()`, `.likelihood_draws()`, `.linear_states()`, `.long_run_variance()`, `.mixture_logsum()`, `.moment_inputs()`, `.ordered_affine_beta_prob()`, `.ordered_allocation()`, `.ordered_dirichlet3_product_prob()`, `.ordered_eval_component()`, `.ordered_inv_abs_moment()`, `.ordered_irwin_hall_product_prob()`, `.ordered_normal_mixture_prob()`, `.ordered_product_s_density()`, `.ordered_scaled_beta_prob()`, `.ordered_simplex_nodes()`, `.ordered_smooth_t_prob()`, `.ordinate_precision()`, `.ordinate_subset()`, `.prior_draws()`, `.r2_balanced_moment()`, `.r2_basis()`, `.r2_contrast()`, `.r2_moment()`, `.r2_open_shapes()`, `.r_shift()`, `.realized_share_density()`, `.realized_total_density()`, `.reduce_linear_component()`, `.region_expression()`, `.removed_density()`, `.resolve_variance_law()`, `.rows_code()`, `.same_variance()`, `.simulate_budget_contrast()`, `.stratified_rng()`, `.structured_bridge()`, `.structured_plan()`, `.structured_side()`, `.structured_simulation()`, `.symmetric_law()`, `.test_partition()`, `.test_piece()`, `.transform_bind()`, `.transform_values()`, `.valid_weights()`, `.variance_law()`, `.zero_covariance()`, `bt_add_constants()`, `bt_chain_stats()`, `bt_coefficients()`, `bt_covariance()`, `bt_density_ratio()`, `bt_draws()`, `bt_effect_probability()`, `bt_gate_draws()`, `bt_gate_inclusion()`, `bt_gate_prior()`, `bt_gate_sum()`, `bt_gaussian()`, `bt_mean_mcse()`, `bt_mixture()`, `bt_model_weights()`, `bt_ordinate()`, `bt_partition_cells()`, `bt_prepare_plot.bt_law()`, `bt_program()`, `bt_program_law()`, `bt_r2_average()`, `bt_r2_budget()`, `bt_r2_law()`, `bt_r2_orbit()`, `bt_random_law()`, `bt_resolve_ycap()`, `bt_rng()`, `bt_spike_gate()`, `bt_test()`, `bt_total_budget_density()`, `bt_total_budget_draws()`, `post_prob.bt_bridge_result()`, `prior()`, `random_variance_allocation()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_allocation_conv.h`, `src/bt_bridge_core.h`, `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gate-dilution.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/jags-target.cpp`, `src/latent_rows.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row_families.h`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |
=======
| Name also occurs in | `.absorb_shares()`, `.beta_quad_nodes()`, `.between_mean_variance()`, `.bind_fit()`, `.bridge_balance()`, `.bridge_declared_states()`, `.bridge_discrete_diagnostics()`, `.bridge_product_estimate()`, `.bridge_space()`, `.bridge_standardize()`, `.bridge_validate_discrete()`, `.bt_curve_quantiles()`, `.bt_weighted_quantiles()`, `.budget_density_at_zero()`, `.budget_factor()`, `.budget_factor_orders()`, `.budget_law_evaluate()`, `.budget_partition()`, `.budget_probability()`, `.budget_range()`, `.budget_share_density()`, `.budget_simulation()`, `.check_draws()`, `.check_gaussian_parts()`, `.chen_weight()`, `.coefficient_at_zero()`, `.compile_model()`, `.conditional_priors()`, `.configuration_laws()`, `.convolve_pair()`, `.count_models()`, `.design_moments()`, `.dilution_weight()`, `.draw_condition()`, `.draw_normalize()`, `.effect_plan()`, `.evidence_error_pct()`, `.gate_log_prior()`, `.gate_pattern_mass()`, `.gauss_rule()`, `.gaussian_code()`, `.gaussian_values()`, `.irwin_hall_cdf()`, `.kernel_log_density()`, `.lattice_average()`, `.likelihood_draws()`, `.line_average()`, `.linear_states()`, `.long_run_variance()`, `.mixture_logsum()`, `.moment_inputs()`, `.ordered_affine_beta_prob()`, `.ordered_allocation()`, `.ordered_dirichlet3_product_prob()`, `.ordered_eval_component()`, `.ordered_inv_abs_moment()`, `.ordered_irwin_hall_product_prob()`, `.ordered_normal_mixture_prob()`, `.ordered_product_s_density()`, `.ordered_scaled_beta_prob()`, `.ordered_simplex_nodes()`, `.ordered_smooth_t_prob()`, `.ordinate_precision()`, `.ordinate_subset()`, `.prior_draws()`, `.r2_balanced_moment()`, `.r2_basis()`, `.r2_contrast()`, `.r2_moment()`, `.r2_open_shapes()`, `.r_shift()`, `.realized_share_density()`, `.realized_total_density()`, `.reduce_linear_component()`, `.region_expression()`, `.removed_density()`, `.resolve_variance_law()`, `.rows_code()`, `.simulate_budget_contrast()`, `.stratified_rng()`, `.structured_bridge()`, `.structured_plan()`, `.structured_side()`, `.structured_simulation()`, `.symmetric_law()`, `.test_partition()`, `.test_piece()`, `.transform_bind()`, `.transform_values()`, `.valid_weights()`, `.variance_law()`, `bt_add_constants()`, `bt_chain_stats()`, `bt_covariance()`, `bt_density_ratio()`, `bt_draws()`, `bt_effect_probability()`, `bt_gate_draws()`, `bt_gate_inclusion()`, `bt_gate_prior()`, `bt_gate_sum()`, `bt_gaussian()`, `bt_mean_mcse()`, `bt_mixture()`, `bt_model_weights()`, `bt_ordinate()`, `bt_partition_cells()`, `bt_prepare_plot.bt_law()`, `bt_program()`, `bt_program_law()`, `bt_r2_average()`, `bt_r2_budget()`, `bt_r2_law()`, `bt_r2_orbit()`, `bt_resolve_ycap()`, `bt_rng()`, `bt_spike_gate()`, `bt_test()`, `bt_total_budget_density()`, `bt_total_budget_draws()`, `post_prob.bt_bridge_result()`, `prior()`, `random_variance_allocation()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_allocation_conv.h`, `src/bt_bridge_core.h`, `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-moves.cpp`, `src/gate-dilution.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/jags-target.cpp`, `src/latent_rows.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_families.h`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |
>>>>>>> 8513bc1c

## Model and estimand of the native dilution factor

For each row of `active` with full-rank design, group terms with identical
predictor sets. Let $`Q_g`$ span group $`g`$ after removing included
strict subsets, with orthonormal columns. Concatenate the groups into
$`Q`$. The native result is $`\log\det(Q^\top Q)`$. R multiplies
this by `power` before adding it to the log prior mass.

## Derivation

1. Use the determinant identity in [`bt_gate_dilution()`](bt_gate_dilution.md). In `add` subtract
   projections onto preceding orthonormal columns of `x`. The squared
   length `size` is the squared diagonal of the triangular QR factor.
   Thus `sum(from)` accumulates the change in log Gram determinant from
   appending the remaining columns to the first `from` columns.
2. Start with `all.sum(0)` for all included columns. For each present
   `group` put its included `strict` subsets first (`below` columns),
   then its own columns, using `owner`. Subtract `part.sum(below)`.
   Reuse a result only for the same group and included set (`key`).

## What must not change

Project out only included lower terms. Orthogonalize terms reading
the same predictors together even when the first such term is absent.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gate-prior.R`
* `tests/testthat/test-maths-allocation-gates.R`
