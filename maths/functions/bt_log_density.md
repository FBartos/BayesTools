<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Log density or log mass in physical units

Scores scalar priors for model calculations and prior curves.

| | |
| --- | --- |
| Function | `bt_log_density()` in [R/laws.R](../../R/laws.R) |
| Refers to | [`.correlation_law()`](dot-correlation_law.md), [`bt_mixture()`](bt_mixture.md), [`prior()`](prior.md) |
| Referred to by | [`bt_law_jags()`](bt_law_jags.md), [`bt_prepare_plot.bt_law()`](bt_prepare_plot.bt_law.md), [`prior()`](prior.md), [`prior_jeffreys()`](prior_jeffreys.md) |
| Name also occurs in | `.budget_density_at_zero()`, `.budget_joint_density()`, `.budget_law_evaluate()`, `.budget_probability()`, `.derived_at()`, `.log_smoothed_density()`, `.realized_total_density()`, `.removed_density()`, `.removed_residual()`, `.share_log_density()`, `.singular_scales()`, `bt_density_ratio()`, `bt_effect_probability()`, `bt_gaussian_ordinate()`, `bt_prepare_plot.bt_law()`, `bt_program_law()`, `bt_shape_ordinate()`, `bt_total_budget_polar()`, `bt_zero_order()` |

## Model and estimand of a prior ordinate

For a continuous law the target is the log density with respect to
Lebesgue measure. For a single point it is the log probability at `x`.

## Derivation

**Step 1.** `.law_log_density()` sets values outside the effective interval to
$`-\infty`$. Inside it subtracts `log_mass` from the base log density
in [`prior()`](prior.md). A point returns zero only at its location.

**Step 2.** For a correlation use the inverse Jacobian in [`.correlation_law()`](dot-correlation_law.md).
For an entirely continuous mixture sum the normalized component
densities with weights $`\pi_j`$ from [`bt_mixture()`](bt_mixture.md).
`parts` contains $`\log\pi_j+\log f_j(x)`$. `.law_logadd()` uses

```math
\log(e^a+e^b)=\max(a,b)+\log(1+e^{-|a-b|})
```

for finite terms, retaining the larger infinite limit where applicable.

## What must not change

A mixture containing any point requires component resolution.
An isolated mass and a density have different units.

## Decisions

None recorded

## Checks

`tests/testthat/test-laws.R`, `tests/testthat/test-component-law.R`, `tests/testthat/test-maths-laws.R`
