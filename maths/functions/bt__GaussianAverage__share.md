<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Which component receives the share

Maps the graph coordinate to the sampled intercept.

| | |
| --- | --- |
| Function | `bt::GaussianAverage::share()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.budget_factor()`, `.budget_factor_orders()`, `.budget_joint_density()`, `.budget_plan()`, `.budget_range()`, `.budget_share_density()`, `.budget_simulation()`, `.budget_zero_orders()`, `.derived_at()`, `.lattice_average()`, `.model_space()`, `.multiply_law()`, `.order_at_one()`, `.ordered_dirichlet3_product_prob()`, `.ordered_share_rows()`, `.ordered_sum_law()`, `.r2_share_draws()`, `.removed_density()`, `.removed_residual()`, `.sampler_budget()`, `.simulate_budget_contrast()`, `.structured_projection()`, `bt_covariance()`, `bt_format_cell()`, `bt_gaussian_inclusion()`, `bt_gaussian_ordinate()`, `bt_grid()`, `bt_law_info()`, `bt_ordinate()`, `bt_program_law()`, `bt_r2_atoms()`, `bt_r2_average()`, `bt_r2_budget()`, `bt_r2_law()`, `bt_r2_probability()`, `bt_r2_sampler()`, `bt_total_budget()`, `bt_total_budget_fraction()`, `bt_total_budget_line()`, `bt_total_budget_polar()`, `bt_total_budget_share()`, `bt_total_budget_total()`, `bt_variance_allocation()`, `prior_R2()`, `src/bt_covariance_factors.h`, `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/group_quadrature.h`, `src/jags-console.cpp`, `src/orbit.h`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the sampled share

Given a raw uniform variance fraction `value`, return the fraction
assigned to the sampled component before applying the inclusion switches.

## Derivation

1. In `SplitCluster` the graph assigns `value` to the integrated
   component. Take its complement there and use `value` elsewhere.

## What must not change

Use the same orientation for the likelihood and the component proposal.

## Decisions

None recorded

## Checks

RoBMA's `tests/testthat/test-gaussian-average.R` checks split variance inclusion.
