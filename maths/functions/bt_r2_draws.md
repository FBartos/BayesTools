<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Realized explained fractions by draw

Reports the total, fixed contribution and within-term divisions of [`bt_r2_budget()`](bt_r2_budget.md).

| | |
| --- | --- |
| Function | `bt_r2_draws()` in [R/r2-budget.R](../../R/r2-budget.R) |
| Refers to | [`bt_r2_budget()`](bt_r2_budget.md) |
| Referred to by | [`bt_r2_budget()`](bt_r2_budget.md) |
| Name also occurs in | none |

## Model and estimand of realized R-squared

For a draw of the switches and allocations, let $`v_\ell`$ be effective
leaf variances in residual units and $`V=\sum_\ell v_\ell`$.
The contribution of a set $`A`$ to realized explained variance is

```math
R_A^2=\frac{\sum_{\ell\in A}v_\ell}{1+V}.
```

This uses the budget's assigned variance even if the fitted design
has correlated terms.

## Derivation

1. `bt_r2_states()` combines constant inclusions, sampled `events`
   and any total event. Multiply `amount` by these states. With
   removal of fraction $`1-S`$, `explained` is $`Sr/(1-r)`$ and the
   total is $`Sr/(1-r+rS)`$. With redistribution a nonempty model
   retains all of $`r`$.
2. Sum all leaves for `total` and leaves without a block for `fixed`.
   Divide term sums by $`V`$ for `shares` (zero at $`V=0`$). A term
   is included if any of its leaves is open.
3. Divide a term's fixed variance by its total for `fixed_share`
   and each random block by the term's random sum for `weights`.
   These within-term ratios are missing at a zero denominator.

## What must not change

Use the same denominator for all contributions to the realized total.
Inclusion follows events even when a numerical value happens to be zero.

## Decisions

None recorded

## Checks

* `tests/testthat/test-r2-budget.R`
* `tests/testthat/test-maths-allocation.R`
