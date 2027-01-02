<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Local derivatives of a selected normal observation

Supplies an optional quadratic approximation for a single row.

| | |
| --- | --- |
| Function | `bt::JointGates::row()` in [src/joint_gates.h](../../src/joint_gates.h) |
| Refers to | none |
| Referred to by | [`bt::JointGates::propose()`](bt__JointGates__propose.md) |
| Name also occurs in | `.allocation_ends()`, `.coefficient_axis()`, `.column_axes()`, `.constant_rows()`, `.derived_at()`, `.linear_limits()`, `.log_smoothed_density()`, `.sampler_budget()`, `.turning_nodes()`, `bt_coefficients()`, `bt_effect_draws()`, `bt_effect_probability()`, `bt_format_cell()`, `bt_gate_draws()`, `bt_linear_law()`, `bt_ordinate()`, `bt_random_coefficients()`, `bt_resolve_cell()`, `bt_table()`, `bt_table_subset()`, `prior_informed()`, `random_sd_source()`, `rbind.bt_table()`, `inst/include/BayesTools_api.h`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_bridge_core.h`, `src/bt_covariance_factors.h`, `src/bt_sampler_plan.h`, `src/bt_summaries.h`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-moves.cpp`, `src/gate-dilution.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/jags-console.cpp`, `src/jags-target.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/nested_intercepts.h`, `src/normal-sweep.cpp`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_families.h`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the row approximation

For a normal row with mean `mu`, precision `precision` $`P`$, observed
value `y` and fixed selection weights `w`, the log density as a function
of the mean is $`-P(y-\mu)^2/2-\log Z(\mu)`$ up to a constant.

## Derivation

1. For sign $`d`$ and cut $`c_j`$, put
   $`t_j=(d\mu-c_j\,\mathrm{se})\sqrt P`$. Summing interval masses
   gives $`Z=w_{\mathrm{last}}+\sum_j(w_j-w_{j+1})\Phi(t_j)`$.
2. Sum the weighted normal densities and their derivatives into `d` and
   `dd`. Thus `slope` is the signed root precision times `d` divided by `mass`.
3. Subtract `slope` from the normal score. The negative second derivative
   is $`P(1+\mathrm{dd}/Z)-\mathrm{slope}^2`$. Use the ordinary normal
   approximation if these derivatives do not give a usable precision.

## What must not change

Apply the direction to the first derivative. The graph supplies the target even when the proposal uses Gaussian derivatives.

## Decisions

None recorded

## Checks

`tests/testthat/test-joint-gates.R` and `maths/checks/joint-gates.py`.
