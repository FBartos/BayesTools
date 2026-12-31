<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Empirical metric of a fixed term

Supplies the scale and direction map for [`bt_r2_coefficients()`](bt_r2_coefficients.md).

| | |
| --- | --- |
| Function | `.r2_basis()` in [R/r2-budget.R](../../R/r2-budget.R) |
| Refers to | [`bt_r2_coefficients()`](bt_r2_coefficients.md) |
| Referred to by | [`bt_explained_variance()`](bt_explained_variance.md), [`bt_r2_coefficients()`](bt_r2_coefficients.md), [`bt_total_budget()`](bt_total_budget.md) |
| Name also occurs in | `.budget_matches()`, `bt_r2_budget()`, `bt_total_budget()` |

## Model and estimand of the variance of a term on the training rows

Sample one training row with probabilities $`\pi_i=w_i/\sum_j w_j`$,
uniform if unweighted. For its predictor $`x_i^\top\beta`$ the target
is $`\mathrm{Var}_\pi(x_i^\top\beta)=\beta^\top M\beta`$.

## Derivation

1. Subtract $`\bar x=\sum_i\pi_i x_i`$. The cross-product of rows
   $`\sqrt{\pi_i}(x_i-\bar x)^\top`$ is `moment`
   $`M=\sum_i\pi_i(x_i-\bar x)(x_i-\bar x)^\top`$.
2. With $`M=R^\top R`$ and upper triangular $`R`$, `map` $`=R^{-1}`$
   sends a unit vector to a coefficient of unit fitted variance.
   For independent centered coefficients with common variance $`s^2`$,
   the expected quadratic form is $`s^2\mathrm{tr}(M)`$, hence `size`.

## What must not change

Use the empirical probability denominator. The exact map requires
full rank after centering. Preserve off-diagonal entries.

## Decisions

None recorded

## Checks

* `tests/testthat/test-r2-budget.R`
* `tests/testthat/test-maths-allocation.R`
