<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Density of the share of a set of open terms

| | |
| --- | --- |
| Function | `.budget_share_density()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`.removed_density()`](dot-removed_density.md), [`bt_total_budget()`](bt_total_budget.md) |
| Referred to by | [`.realized_share_density()`](dot-realized_share_density.md), [`bt_total_budget_share()`](bt_total_budget_share.md) |
| Name also occurs in | `.budget_joint_density()`, `.realized_share_density()`, `bt_total_budget_polar()` |

## Model and estimand of the share of the open terms

The density of $`R^*=U/T_*^2`$ in [`bt_total_budget()`](bt_total_budget.md) given the open terms $`S`$.

## Derivation

**Step 1.** Without closed terms or under redistribution $`R^*=R`$.

**Step 2.** Under absorption $`R^*=RX`$ with
$`X=\sum_{j\in S}\phi_j\sim\mathrm{Beta}(a,b)`$, where $`a`$ and $`b`$ are
the sums of the concentrations of the open and closed terms. $`X`$
and $`R`$ are independent, so that

```math
f(r)=\int_{r/R_u}^{\min(1,r/R_l)}f_R(r/x)\,\frac{x^{a-2}(1-x)^{b-1}}{\mathrm B(a,b)}\,dx
```

for $`R\in(R_l,R_u)`$. Under removal see [`.removed_density()`](dot-removed_density.md). `exact()` uses the trapezoidal rule in a stretched
logit of the position of $`x`$ between its limits.

**Step 3.** With the order $`c`$ of $`f_R`$ the leading term for small $`r`$ is
$`r^{\min(a,c)-1}`$, times $`\log(1/r)`$ for $`a=c`$. Below
$`\log r=-40`$ `tail()` extrapolates with $`r^{a-1}`$ and $`r^{c-1}`$, or
with $`r^{a-1}`$ and $`r^{a-1}\log(1/r)`$, and coefficients from two values.
Other terms, some with a logarithm, are smaller by a power of $`r`$.

**Step 4.** For a share between zero and one a spline of the log density in the logit of
$`r`$ replaces repeated integration.

## What must not change

Use logarithms of both $`r`$ and $`1-r`$. Either can be too small for the
difference from one.

## Decisions

None recorded

## Checks

* `tests/testthat/test-total-budget.R`
* `maths/checks/total-budget.py`
