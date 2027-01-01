<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Metric of a fixed term

Supplies the scale and direction map for [`bt_r2_coefficients()`](bt_r2_coefficients.md) and [`bt_total_budget()`](bt_total_budget.md).

| | |
| --- | --- |
| Function | `.r2_basis()` in [R/r2-budget.R](../../R/r2-budget.R) |
| Refers to | [`bt_r2_coefficients()`](bt_r2_coefficients.md), [`bt_total_budget()`](bt_total_budget.md) |
| Referred to by | [`bt_r2_coefficients()`](bt_r2_coefficients.md), [`bt_total_budget()`](bt_total_budget.md) |
| Name also occurs in | `.budget_matches()`, `bt_r2_budget()`, `bt_total_budget()` |

## Model and estimand of the variance of a term

Sample one training row with probabilities $`\pi_i=w_i/\sum_j w_j`$,
uniform if unweighted. For its predictor $`x_i^\top\beta`$ the target
is $`\mathrm{Var}(x_i^\top\beta)=\beta^\top M\beta`$. If the term has factors
with meandif or orthonormal contrasts, replace their levels by independent
uniform draws from all declared levels, as in a balanced design. All other predictors
keep the values of the sampled row.

## Derivation

**Step 1.** Without such a factor subtract $`\bar x=\sum_i\pi_i x_i`$. The
cross-product of rows $`\sqrt{\pi_i}(x_i-\bar x)^\top`$ is `moment`
$`M=\sum_i\pi_i(x_i-\bar x)(x_i-\bar x)^\top`$.

**Step 2.** With them a column is $`x_{i,ac}=r_{ia}C_{\ell_ic}`$, where $`C`$ has
one row for each cell $`\ell`$ of the levels of these factors and $`r_{ia}`$
is the product of all other predictors. Both contrasts satisfy, for $`k`$ levels,

```math
\sum_\ell C_{\ell c}=0,\qquad C^\top C=\kappa I_{k-1},\qquad \sum_cC_{\ell c}^2=\kappa\frac{k-1}{k},
```

with $`\kappa=1`$ for orthonormal and $`\kappa=k/(k-1)`$ for meandif contrasts, and
products over several factors keep the three properties: with $`m`$ cells and
$`d`$ columns, $`C^\top C=\kappa I_d`$ and $`\sum_cC_{\ell c}^2=\kappa d/m`$. For
uniform $`\ell`$ the mean is zero and

```math
M_{(a,c),(b,c')}=\mathrm E_\pi[r_ar_b]\,\frac{\kappa}{m}I_{cc'}=I_{cc'}\frac1d\sum_{c''}\mathrm E_\pi[x_{ac''}x_{bc''}].
```

The last form needs only the columns of the data. It does not depend on
the number of rows of each level, because $`\sum_cC_{\ell c}^2`$ is the same for all levels.
Add the saved column `shift` first, because the products define these moments.

**Step 3.** With $`M=R^\top R`$ and upper triangular $`R`$, `map` $`=R^{-1}`$
sends a unit vector to a coefficient of unit variance.
For independent centered coefficients with common variance $`s^2`$,
the expected quadratic form is $`s^2\mathrm{tr}(M)`$, hence `size`.

**Step 4.** For one such factor $`M=\kappa I/k`$. The effects $`C\beta`$ of the levels then have
a uniform direction among all vectors with sum zero and the mean square of the
share, so that the levels are exchangeable.

## What must not change

Use the empirical probability denominator. Every column needs a positive
variance in this metric, and the exact map requires full rank. Preserve off-diagonal entries. The prior of the levels of a factor with these
contrasts depends on their number and never on the number of rows of each level.

## Decisions

`2026-12-31-factor-share-of-r2-priors`

## Checks

* `tests/testthat/test-r2-budget.R`
* `tests/testthat/test-maths-allocation.R`
