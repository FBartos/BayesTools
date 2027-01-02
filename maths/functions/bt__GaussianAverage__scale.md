<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Effective SD multiplier

Defines the coordinate held by [`GaussianAverage::propose()`](bt__GaussianAverage__propose.md).

| | |
| --- | --- |
| Function | `bt::GaussianAverage::scale()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | [`bt::GaussianAverage::propose()`](bt__GaussianAverage__propose.md) |
| Referred to by | [`bt::GaussianAverage::propose()`](bt__GaussianAverage__propose.md) |
| Name also occurs in | `.bind_samplers()`, `.bridge_coefficients()`, `.bridge_rank()`, `.bridge_space()`, `.bt_axis_defaults()`, `.bt_bf_round_dir()`, `.bt_component_open_limit()`, `.bt_validate_column_data()`, `.budget_partition()`, `.budget_plan()`, `.budget_probability()`, `.check_gaussian_parts()`, `.check_r_matrix()`, `.compile_model()`, `.conditional_priors()`, `.conv_law_tails()`, `.design_build()`, `.design_matrix()`, `.effect_pair()`, `.effect_parts()`, `.effect_plan()`, `.gaussian_average_plan()`, `.jump_plan()`, `.lattice_average()`, `.law_parameters()`, `.moment_jags()`, `.ordered_inv_abs_moment()`, `.ordinate_integrate()`, `.reduce_linear_component()`, `.sampler_components()`, `.sampler_normal()`, `.sampler_unit()`, `.simulate_budget_contrast()`, `.single_law_probability()`, `.singular_scales()`, `.smooth_columns()`, `.structured_bridge()`, `.structured_masks()`, `.structured_plan()`, `.structured_recipe()`, `.structured_side()`, `.structured_simulation()`, `.transform_bind()`, `bt_affine()`, `bt_allocation_tree()`, `bt_averaged_loglik()`, `bt_basis()`, `bt_column_spec()`, `bt_continuous_support()`, `bt_covariance()`, `bt_design()`, `bt_design_rounding()`, `bt_effect_law()`, `bt_effect_probability()`, `bt_format_table()`, `bt_gaussian_ordinate()`, `bt_initial()`, `bt_law_info()`, `bt_law_jags()`, `bt_law_probability()`, `bt_light_tails()`, `bt_linear_coordinates()`, `bt_mean_mcse()`, `bt_ordinate()`, `bt_original_design()`, `bt_program_law()`, `bt_r2_average()`, `bt_r2_coefficients()`, `bt_r2_law()`, `bt_r2_probability()`, `bt_r2_sampler()`, `bt_r2_sds()`, `bt_regression()`, `bt_rescale()`, `bt_sampler_program()`, `bt_structured_draws()`, `bt_total_budget_line()`, `bt_total_budget_plan()`, `prior_factor()`, `prior_informed()`, `prior_jeffreys()`, `prior_regularized()`, `random_variance_allocation()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_allocation_conv.h`, `src/bt_bridge_core.h`, `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-law.cpp`, `src/effect-moves.cpp`, `src/gate-dilution.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/jags-console.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/nested_intercepts.h`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_families.h`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the preserved scale

For sampled share `r` and gate `x[2]`, retain the integrated share
in the mapping even when its own switch is closed.

## Derivation

1. Sum the fractions $`1-r+r\,x_2`$ and take a square root to
   convert a variance multiplier to an SD multiplier.

## What must not change

This is a proposal coordinate. The graph still applies both switches.

## Decisions

None recorded

## Checks

`maths/checks/gaussian-average.py` and RoBMA's `tests/testthat/test-gaussian-average.R`.
