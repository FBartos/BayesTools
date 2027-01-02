<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional coefficients of a Gaussian mixture cell

Restores active and dormant coefficients after choosing the cell.

| | |
| --- | --- |
| Function | `bt::GaussianAverage::coefficients()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | [`bt::GaussianAverage::cells()`](bt__GaussianAverage__cells.md) |
| Referred to by | [`bt::positive()`](bt__positive.md) |
| Name also occurs in | `.configuration_laws()`, `.gated_multiplier()`, `.gaussian_code()`, `.gaussian_values()`, `.ordinate_multipliers()`, `.rows_code()`, `.sampler_budget()`, `.sampler_multipliers()`, `bt_explained_variance()`, `bt_formula_at()`, `bt_gaussian_effects()`, `bt_gaussian_inclusion()`, `bt_gaussian_loglik()`, `bt_gaussian_ordinate()`, `bt_gaussian_sampler()`, `bt_r2_sampler()`, `bt_structured_draws()`, `random_monitor()`, `src/bt_allocation_conv.h`, `src/bt_covariance_factors.h`, `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/jags-console.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/nested_intercepts.h`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the conditional regression

Given the cell, integrate the active regression for the slope draw.
Given that slope, the active coefficient vector has normal precision
$`LL^\top`$. Dormant raw nodes have their prior laws.

## Derivation

1. Apply the mask. For branch 8 or 9 multiply `positive()` by `c.sd`
   for that slope. Draw each absent half-Cauchy from the absolute ratio
   of independent standard normals times its prior scale.
2. Inactive normal nodes get prior draws but their fitted entries stay zero.
3. With active slope $`s`$ and independent standard normal $`\xi`$,
   solve $`L^\top\beta=h-vs+\xi`$ using `c.h` and `c.v` from
   [`GaussianAverage::cells()`](bt__GaussianAverage__cells.md). This gives covariance $`(LL^\top)^{-1}`$.

## What must not change

Distinguish raw `x` from the gated predictor `beta`. Never feed an inactive slope to the solve.

## Decisions

None recorded

## Checks

RoBMA's `tests/testthat/test-gaussian-average.R` checks the posterior coefficient means.
