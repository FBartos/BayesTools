<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Residual scale conditionals

| | |
| --- | --- |
| Function | `bt::ReducedSampler::scale()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::coefficient_prior()`](bt__ReducedSampler__coefficient_prior.md), [`bt::budget::independent()`](bt__budget__independent.md), [`bt::budget::slice()`](bt__budget__slice.md) |
| Referred to by | none |
| Name also occurs in | `.bind_samplers()`, `.bridge_coefficients()`, `.bridge_rank()`, `.bridge_space()`, `.bt_axis_defaults()`, `.bt_bf_round_dir()`, `.bt_component_open_limit()`, `.bt_validate_column_data()`, `.budget_partition()`, `.budget_plan()`, `.budget_probability()`, `.check_gaussian_parts()`, `.check_r_matrix()`, `.compile_model()`, `.conditional_priors()`, `.conv_law_tails()`, `.design_build()`, `.design_matrix()`, `.effect_pair()`, `.effect_parts()`, `.effect_plan()`, `.gaussian_average_plan()`, `.jump_plan()`, `.lattice_average()`, `.law_parameters()`, `.moment_jags()`, `.ordered_inv_abs_moment()`, `.ordinate_integrate()`, `.reduce_linear_component()`, `.sampler_components()`, `.sampler_normal()`, `.sampler_unit()`, `.simulate_budget_contrast()`, `.single_law_probability()`, `.singular_scales()`, `.smooth_columns()`, `.structured_bridge()`, `.structured_masks()`, `.structured_plan()`, `.structured_recipe()`, `.structured_side()`, `.structured_simulation()`, `.transform_bind()`, `bt_affine()`, `bt_allocation_tree()`, `bt_averaged_loglik()`, `bt_basis()`, `bt_column_spec()`, `bt_continuous_support()`, `bt_covariance()`, `bt_design()`, `bt_design_rounding()`, `bt_effect_law()`, `bt_effect_probability()`, `bt_format_table()`, `bt_gaussian_ordinate()`, `bt_initial()`, `bt_law_info()`, `bt_law_jags()`, `bt_law_probability()`, `bt_light_tails()`, `bt_linear_coordinates()`, `bt_mean_mcse()`, `bt_ordinate()`, `bt_original_design()`, `bt_program_law()`, `bt_r2_average()`, `bt_r2_coefficients()`, `bt_r2_law()`, `bt_r2_probability()`, `bt_r2_sampler()`, `bt_r2_sds()`, `bt_regression()`, `bt_rescale()`, `bt_sampler_program()`, `bt_structured_draws()`, `bt_total_budget_line()`, `bt_total_budget_plan()`, `prior_factor()`, `prior_informed()`, `prior_jeffreys()`, `prior_regularized()`, `random_variance_allocation()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_allocation_conv.h`, `src/bt_bridge_core.h`, `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-law.cpp`, `src/effect-moves.cpp`, `src/gate-dilution.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/jags-console.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/nested_intercepts.h`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_families.h`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of residual scale conditionals

Given relative loadings, update $`t=\log s`$ under the transformed scale priors
and integrated Gaussian likelihood. Use both fixed standardized and fixed physical
coefficient conditionings.

## Derivation

1. Write physical coefficients as $`s e_B+b`$. Expand their quadratic into `same`
   times $`s^2`$, `cross` times $`s`$ and `other`. At fixed $`e_B,b`$, the
   variable log likelihood is $`-nt-(\mathrm{cross}/s+\mathrm{other}/s^2)/2`$.
2. Differentiation gives $`\mathrm{other}\,u^2+\mathrm{cross}\,u/2=n`$ at
   $`u=1/s`$ with curvature $`n+\mathrm{other}\,u^2`$. Use these to initialize
   [`budget::independent()`](bt__budget__independent.md) or use [`budget::slice()`](bt__budget__slice.md) for irregular cases.
3. At fixed physical coefficients use their current `fit` in
   $`-nt-\mathrm{fit}/(2s^2)`$. The likelihood mode is
   $`\log(\mathrm{fit}/n)/2`$ with curvature $`2n`$. Include
   [`coefficient_prior()`](bt__ReducedSampler__coefficient_prior.md) in this conditional and restore standardized coordinates.

## What must not change

Both steps require the residual prior and the changing physical SD priors. Keep
inactive physical scales unchanged.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
