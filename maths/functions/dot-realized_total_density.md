<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Density of the realized total with and without open terms

| | |
| --- | --- |
| Function | `.realized_total_density()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`.removed_residual()`](dot-removed_residual.md), [`bt_total_budget()`](bt_total_budget.md), [`bt_total_budget_total()`](bt_total_budget_total.md) |
| Referred to by | [`.budget_density_at_zero()`](dot-budget_density_at_zero.md), [`.budget_factor()`](dot-budget_factor.md) |
| Name also occurs in | `.budget_factor()` |

## Model and estimand of the density of the realized total

The density of $`T_*`$ in [`bt_total_budget_total()`](bt_total_budget_total.md) under removal.

## Derivation

**Step 1.** Let $`p`$ be the probability that all terms are closed given $`T>0`$. Then

```math
f(t)=p\,f_\tau(t)+(1-p)\,\mathrm E\{f_T(t/Q)/Q\mid S\ne\emptyset\}
```

with the density $`f_\tau`$ of [`.removed_residual()`](dot-removed_residual.md) and $`Q=\sqrt{1-R(1-X)}`$.

**Step 2.** The simulated multiples give the expectation. Without open terms $`X=0`$, and
$`\mathrm E\,Q^{-1}=\mathrm E(1-R)^{-1/2}`$ can be finite while the variance of its
simulated mean is infinite.

## What must not change

The density at zero has to agree with that of the posterior, which is exact in every state.

## Decisions

`2026-12-31-heterogeneity-prior-is-the-total`

## Checks

`tests/testthat/test-total-budget.R`
