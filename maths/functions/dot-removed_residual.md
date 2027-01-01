<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Density of the residual SD without open terms under removal

| | |
| --- | --- |
| Function | `.removed_residual()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`.removed_density()`](dot-removed_density.md), [`bt_total_budget()`](bt_total_budget.md) |
| Referred to by | [`.realized_total_density()`](dot-realized_total_density.md) |
| Name also occurs in | `.budget_joint_density()`, `.realized_total_density()` |

## Model and estimand of the residual SD under removal

In [`bt_total_budget()`](bt_total_budget.md) with removal, return the density of $`\tau=T\sqrt{1-R}`$.

## Derivation

**Step 1.** $`T`$ and $`R`$ are independent, so that

```math
f(\tau)=\int f_R(\rho)\,(1-\rho)^{-1/2}f_T\{\tau(1-\rho)^{-1/2}\}\,d\rho.
```

**Step 2.** $`T\in(T_l,T_u)`$ limits $`1-\rho`$ to
$`(\tau^2/T_u^2,\tau^2/T_l^2)`$. Use the trapezoidal rule in the logit of the
position of $`1-\rho`$ between its limits, with nodes as in [`.removed_density()`](dot-removed_density.md). The
second change of the integrand is at $`1-\rho`$ near $`(\tau/m)^2`$ for the median $`m`$ of $`T`$.

**Step 3.** At $`\tau=0`$ the order of the density is the smaller of the order of $`f_T`$ and twice the order
$`o`$ of $`f_R`$ at one. Return the limit, which is $`f_T(0)\mathrm E(1-R)^{-1/2}`$
if $`f_T`$ has the order one and $`2o>1`$. It is also finite if $`2o=1`$ and the order of
$`f_T`$ is above one, and infinite if both orders are one. The value at a negligible
$`\tau`$ replaces a finite limit.

## What must not change

The same density applies to every set of open terms.

## Decisions

`2026-12-31-heterogeneity-prior-is-the-total`

## Checks

`tests/testthat/test-total-budget.R`
