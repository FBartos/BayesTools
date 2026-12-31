<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior of a contrast with coordinates of a divided total

Supplies [`bt_linear_probability()`](bt_linear_probability.md), [`bt_linear_density()`](bt_linear_density.md) and
[`bt_linear_partition()`](bt_linear_partition.md) if a weight belongs to a coordinate of [`bt_total_budget()`](bt_total_budget.md).

| | |
| --- | --- |
| Function | `.simulate_budget_contrast()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`bt_linear_density()`](bt_linear_density.md), [`bt_linear_partition()`](bt_linear_partition.md), [`bt_linear_probability()`](bt_linear_probability.md), [`bt_total_budget()`](bt_total_budget.md) |
| Referred to by | [`bt_linear_density()`](bt_linear_density.md) |
| Name also occurs in | `.budget_contrast()` |

## Model and estimand of a contrast with a divided total

Return the prior of $`C=\sum_jw_j\beta_j+w_\tau\tau+\sum_lw_l\theta_l`$ with
other coordinates $`\theta`$, over all gates or, if `conditional`, given that a
gate of the event is open.

## Derivation

1. Given shares, directions and gates, $`C=TQ+O`$ with $`O`$ from the other
   coordinates. Draw everything from the prior with a fixed seed.
2. If another coordinate $`\theta_l`$ with weight $`w_l`$ has a continuous
   prior in a draw, integrate it exactly. The density at $`x`$ is the average of
   $`f_l((x-C_{-l})/w_l)/|w_l|`$, and probabilities follow in the same way.
3. Otherwise integrate $`T`$: average $`f_T((x-O)/Q)/|Q|`$.
4. Draws in which every coordinate is a point are atoms at $`O`$. Their
   fraction is the probability of the atom. All averages use the
   number of draws of the event.
5. At $`x=O`$ step 3 averages $`1/|Q|`$, which can have no finite variance, so
   that the density there is missing.

## What must not change

Apply the event before averaging. A point keeps its probability and has no density.

## Decisions

None recorded

## Checks

`tests/testthat/test-total-budget.R`
