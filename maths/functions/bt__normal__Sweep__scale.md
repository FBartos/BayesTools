<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional density of a log scale

Updates one multiplier of the prior scales in [`Sweep::run()`](bt__normal__Sweep__run.md).

| | |
| --- | --- |
| Function | `bt::normal::Sweep::scale()` in [src/normal_sweep.h](../../src/normal_sweep.h) |
| Refers to | [`bt::normal::Scale::log_density()`](bt__normal__Scale__log_density.md), [`bt::normal::ScaleDensity::operator()`](bt__normal__ScaleDensity__operator.md), [`bt::normal::Sweep::run()`](bt__normal__Sweep__run.md) |
| Referred to by | [`bt::normal::ScaleDensity::operator()`](bt__normal__ScaleDensity__operator.md), [`bt::normal::Sweep::run()`](bt__normal__Sweep__run.md) |
| Name also occurs in | `.bind_samplers()`, `.bridge_coefficients()`, `.bridge_rank()`, `.bridge_space()`, `.bt_axis_defaults()`, `.bt_bf_round_dir()`, `.bt_component_open_limit()`, `.bt_validate_column_data()`, `.budget_partition()`, `.budget_plan()`, `.budget_probability()`, `.check_gaussian_parts()`, `.check_r_matrix()`, `.compile_model()`, `.conditional_priors()`, `.conv_law_tails()`, `.design_build()`, `.design_matrix()`, `.effect_pair()`, `.effect_parts()`, `.effect_plan()`, `.gaussian_average_plan()`, `.jump_plan()`, `.lattice_average()`, `.law_parameters()`, `.moment_jags()`, `.ordered_inv_abs_moment()`, `.ordinate_integrate()`, `.reduce_linear_component()`, `.sampler_components()`, `.sampler_normal()`, `.sampler_unit()`, `.simulate_budget_contrast()`, `.single_law_probability()`, `.singular_scales()`, `.smooth_columns()`, `.structured_bridge()`, `.structured_masks()`, `.structured_plan()`, `.structured_recipe()`, `.structured_side()`, `.structured_simulation()`, `.transform_bind()`, `bt_affine()`, `bt_allocation_tree()`, `bt_averaged_loglik()`, `bt_basis()`, `bt_column_spec()`, `bt_continuous_support()`, `bt_covariance()`, `bt_design()`, `bt_design_rounding()`, `bt_effect_law()`, `bt_effect_probability()`, `bt_format_table()`, `bt_gaussian_ordinate()`, `bt_initial()`, `bt_law_info()`, `bt_law_jags()`, `bt_law_probability()`, `bt_light_tails()`, `bt_linear_coordinates()`, `bt_mean_mcse()`, `bt_ordinate()`, `bt_original_design()`, `bt_program_law()`, `bt_r2_average()`, `bt_r2_coefficients()`, `bt_r2_law()`, `bt_r2_probability()`, `bt_r2_sampler()`, `bt_r2_sds()`, `bt_regression()`, `bt_rescale()`, `bt_sampler_program()`, `bt_structured_draws()`, `bt_total_budget_line()`, `bt_total_budget_plan()`, `prior_factor()`, `prior_informed()`, `prior_jeffreys()`, `prior_regularized()`, `random_variance_allocation()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_allocation_conv.h`, `src/bt_bridge_core.h`, `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-law.cpp`, `src/effect-moves.cpp`, `src/gate-dilution.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/jags-console.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/nested_intercepts.h`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_families.h`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of a log scale

Given gates and other scales, integrate all open coefficients. For
$`t=\log s`$ preserve the density proportional to $`p_t(t)M(s)`$.
Here $`M`$ is the marginal likelihood and `prior` supplies the
conditional prior in log SD units, including any budget dependence.

## Derivation

**Step 1.** For a node $`x>0`$ with $`s=x^a`$, `Laws` uses
$`p_t(t)=p_x(e^{t/a})e^{t/a}/|a|`$ up to constants. Latent
scales use [`Scale::log_density()`](bt__normal__Scale__log_density.md). With no open columns affected,
the likelihood is constant and the update uses the prior kernel.

**Step 2.** Unsweep the affected open columns `open`. Other open coefficients
remain integrated out. Removing the old prior leaves likelihood
score $`b`$ and curvature $`F`$. For their Gram block
$`H=LL^\top`$, set $`B=\mathrm{diag}(D_i/\mathrm{unit})`$
with `unit` the old scale. Write

```math
e=m+s B L^{-\top}y,\qquad y\sim N(0,I).
```

For $`q`$ affected open columns the Jacobian $`s^q|B|/|L|`$
cancels the square root of the prior precision determinant.

**Step 3.** Substitution gives [`ScaleDensity::operator()`](bt__normal__ScaleDensity__operator.md) the arguments

```math
w=L^{-1}B(b-Fm),\qquad K=L^{-1}BFB L^{-\top}.
```

Subtracting the stored curvature times the mean cancels the old
prior score exactly in algebra. `rebuild` omits the prior at assembly
when subtraction could erase the likelihood.

**Step 4.** Slice `density` on the log scale. Replace the old precision and
score for all affected columns, then sweep the open ones again.

## What must not change

A scale affecting a correlated block acts on the whole block.
Update closed columns too so a later gate sees the new scale.

## Decisions

None recorded

## Checks

* `tests/testthat/test-normal-sweep.R`
* `tests/testthat/test-r2-sampler.R`
