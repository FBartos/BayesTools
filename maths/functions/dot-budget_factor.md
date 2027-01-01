<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Priors of the coordinates of a divided total

Supplies the density, probabilities and quantiles of a law of [`bt_total_budget()`](bt_total_budget.md).

| | |
| --- | --- |
| Function | `.budget_factor()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`.realized_share_density()`](dot-realized_share_density.md), [`.realized_total_density()`](dot-realized_total_density.md), [`bt_total_budget()`](bt_total_budget.md) |
| Referred to by | [`.budget_density_at_zero()`](dot-budget_density_at_zero.md), [`bt_total_budget_total()`](bt_total_budget_total.md) |
| Name also occurs in | `.budget_law_evaluate()`, `.budget_law_quantile()` |

## Model and estimand of a marginal prior of the divided total

Return the prior of one coefficient given that its gate is open, of the residual
SD, or of the realized share given at least one open term. The total is open
in all of them. Average over the other gates, the shares and the directions.

## Derivation

**Step 1.** In [`bt_total_budget()`](bt_total_budget.md) every coordinate is $`Y=TQ`$ with a multiple
$`Q`$ of the shares, gates and directions that is independent of $`T`$.
Hence

```math
f_Y(y)=\mathrm E_Q[f_T(y/Q)/|Q|],\qquad P(Y\le y)=\mathrm E_Q[P(TQ\le y\mid Q)].
```

The share is $`RX`$ with $`X`$ in place of $`Q`$. Under removal it is at most $`y`$
if $`R\le y/(y+X(1-y))`$.

**Step 2.** The expectation is an average over 40,000 draws of $`Q`$ from
`.budget_simulation()` with a fixed seed. The law of $`T`$ enters exactly.
`.group_multiples()` replaces ordered draws by the means of groups that
are smallest at both ends.

**Step 3.** [`.realized_share_density()`](dot-realized_share_density.md) replaces the average for the density of the
share by a sum over the sets of open terms, and [`.realized_total_density()`](dot-realized_total_density.md) the one for
the total by the exact density of the states without open terms.

## What must not change

Condition on the own gate and on the total only. The number of draws is a
numerical setting.

## Decisions

None recorded

## Checks

`tests/testthat/test-total-budget.R`
