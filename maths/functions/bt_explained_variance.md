<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Variance explained by the terms of a design

| | |
| --- | --- |
| Function | `bt_explained_variance()` in [R/r2-budget.R](../../R/r2-budget.R) |
| Refers to | [`bt_design()`](bt_design.md) |
| Referred to by | [`bt_total_budget()`](bt_total_budget.md), [`bt_total_budget_draws()`](bt_total_budget_draws.md) |
| Name also occurs in | none |

## Model and estimand of the explained variance

Sample a row of the design with probabilities $`\pi_i`$ proportional to the
weights, equal without them. For a draw of the coefficients return

```math
\mathrm{Var}_\pi(x_i^\top\beta)=\beta^\top M\beta,\qquad \mathrm{Var}_\pi(x_{ij}^\top\beta_j)=\beta_j^\top M_{jj}\beta_j
```

for all terms together (`total`) and for each term $`j`$ on its own (`terms`).
These are variances in the rows of the data, also for factors.

## Derivation

`.r2_moment()` is the variance matrix $`M`$ of the columns.
$`M_{jj}`$ is its block of term $`j`$. An intercept has no variance.

## What must not change

The total contains the covariances between the terms. The variances of single
terms therefore do not add up to it.

## Decisions

`2026-12-31-heterogeneity-prior-is-the-total`

## Checks

`tests/testthat/test-total-budget.R`
