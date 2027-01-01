<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Density of the realized share over sets of open terms

| | |
| --- | --- |
| Function | `.realized_share_density()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`.budget_share_density()`](dot-budget_share_density.md), [`bt_total_budget()`](bt_total_budget.md), [`bt_total_budget_share()`](bt_total_budget_share.md) |
| Referred to by | [`.budget_factor()`](dot-budget_factor.md) |
| Name also occurs in | `.budget_factor()` |

## Model and estimand of the density of the realized share

The density of $`R^*`$ in [`bt_total_budget_share()`](bt_total_budget_share.md).

## Derivation

Given the set $`S`$ of open terms the density is that of
[`.budget_share_density()`](dot-budget_share_density.md), which depends on $`S`$ only by
$`\sum_{j\in S}\alpha_j`$. Sum over the values of this sum with their prior
probabilities given $`T>0`$ and $`S\ne\emptyset`$. All sets are enumerated
for up to 12 terms, and the simulated ones are used otherwise.

## Decisions

None recorded

## Checks

`tests/testthat/test-total-budget.R`
