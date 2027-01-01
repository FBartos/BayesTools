<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Total, explained and residual SD of draws of a divided total

| | |
| --- | --- |
| Function | `bt_total_budget_draws()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`bt_explained_variance()`](bt_explained_variance.md), [`bt_total_budget()`](bt_total_budget.md) |
| Referred to by | [`bt_total_budget()`](bt_total_budget.md) |
| Name also occurs in | `bt_total_budget_polar()` |

## Model and estimand of the parts of a divided total

For a draw $`(\beta,\tau)`$ of the coordinates of [`bt_total_budget()`](bt_total_budget.md) return

```math
V_j=\beta_j^\top M_j\beta_j,\quad U=\sum_jV_j,\quad T=\sqrt{U+c(\psi)\tau^2},\quad R^*=U/T^2.
```

## Derivation

These are the definitions of [`bt_total_budget()`](bt_total_budget.md) solved for $`T`$ and
$`R^*`$. Under removal $`T`$ is the realized total $`T_*`$. The model does not determine
the declared one if a term is closed. The share is missing at $`T=0`$.

## What must not change

$`U`$ adds the variances of the terms without their covariances, as the prior does.
[`bt_explained_variance()`](bt_explained_variance.md) gives the variance of their sum.

## Decisions

`2026-12-31-heterogeneity-prior-is-the-total`

## Checks

`tests/testthat/test-total-budget.R`
