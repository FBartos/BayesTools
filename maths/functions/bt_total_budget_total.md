<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior of the realized total

| | |
| --- | --- |
| Function | `bt_total_budget_total()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`.budget_factor()`](dot-budget_factor.md), [`bt_total_budget()`](bt_total_budget.md) |
| Referred to by | [`.realized_total_density()`](dot-realized_total_density.md) |
| Name also occurs in | none |

## Model and estimand of the realized total

In [`bt_total_budget()`](bt_total_budget.md) return the prior of $`T_*=\sqrt{\sum_jV_j+\tau^2}`$ given $`T>0`$,
averaged over the gates of the terms.

## Derivation

Under absorption and redistribution $`T_*=T`$. Under removal
$`T_*=T\sqrt{1-R(1-X)}`$ with $`X=\sum_jg_j\phi_j`$, whose multiple of $`T`$ is
independent of $`T`$ and between $`\sqrt{1-R_u}`$ and one. [`.budget_factor()`](dot-budget_factor.md) averages over it.

## Decisions

`2026-12-31-heterogeneity-prior-is-the-total`

## Checks

`tests/testthat/test-total-budget.R`
