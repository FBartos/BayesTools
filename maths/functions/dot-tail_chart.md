<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Coordinate of the proposal of IWMDE

| | |
| --- | --- |
| Function | `.tail_chart()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`.chen_weight()`](dot-chen_weight.md), [`bt_ordinate()`](bt_ordinate.md) |
| Referred to by | none |
| Name also occurs in | `bt_total_budget_plan()` |

## Model and estimand of a proposal with compressed tails

[`bt_ordinate()`](bt_ordinate.md) can use any proposal of integral one. Return draws in the
coordinate $`w=\operatorname{asinh}((x-m)/s)`$ for [`.chen_weight()`](dot-chen_weight.md).

## Derivation

**Step 1.** Take $`m`$ as the median and $`s`$ as three times the scaled median absolute
deviation of the draws, the same for all of them. The coordinate is nearly
linear within $`m\pm s`$ and logarithmic far from it.

**Step 2.** If the plan integrates over $`u`$, the proposal of $`u`$ is that of $`w`$
times

```math
\frac{dw}{du}=\frac{dx}{du}\,\frac{1}{s\sqrt{1+((x-m)/s)^2}}.
```

## What must not change

One coordinate for all draws: a center that depends on the focal value of the
draw would not give a density of integral one.

## Decisions

None recorded

## Checks

`tests/testthat/test-total-budget.R`
