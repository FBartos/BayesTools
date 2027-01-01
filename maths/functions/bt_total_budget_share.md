<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior of the realized share of the regression terms

| | |
| --- | --- |
| Function | `bt_total_budget_share()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`.budget_share_density()`](dot-budget_share_density.md), [`bt_total_budget()`](bt_total_budget.md) |
| Referred to by | [`.realized_share_density()`](dot-realized_share_density.md) |
| Name also occurs in | `.realized_total_density()` |

## Model and estimand of the realized share

In [`bt_total_budget()`](bt_total_budget.md) return the prior of $`R^*=\sum_jV_j/T_*^2`$ given
$`T>0`$ and at least one open term. Its weight is the probability of an open
term given $`T>0`$. Without an open term the share is zero.

## Derivation

1. Under redistribution $`R^*=R`$. Under absorption $`R^*=RX`$ with
   $`X=\sum_jg_j\phi_j`$. Under removal $`R^*=RX/(1-R+RX)`$. See [`.budget_share_density()`](dot-budget_share_density.md).
2. The weight is one minus the probability that all terms are closed while the
   total is open, divided by `total_inclusion`. It is one if a term is always open.

## What must not change

$`T`$ and $`R^*`$ are independent given the gates. $`T_*`$ and $`R^*`$ are
in general dependent under removal with a closed term.

## Decisions

`2026-12-31-heterogeneity-prior-is-the-total`

## Checks

`tests/testthat/test-total-budget.R`
