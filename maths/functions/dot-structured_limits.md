<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Support endpoints for ordered terms

Computes the ordered part of each gate configuration for [`bt_continuous_support()`](bt_continuous_support.md).

| | |
| --- | --- |
| Function | `.structured_limits()` in [R/structured-laws.R](../../R/structured-laws.R) |
| Refers to | [`bt_continuous_support()`](bt_continuous_support.md), [`bt_ordered_contrast()`](bt_ordered_contrast.md) |
| Referred to by | [`bt_continuous_support()`](bt_continuous_support.md), [`bt_ordered_contrast()`](bt_ordered_contrast.md) |
| Name also occurs in | `.linear_limits()` |

## Model and estimand of ordered support bounds

Fix the gate vector. For open units with signed totals in intervals
$`[L_u,U_u]`$ and reduced allocation contrasts $`h_u(p)`$ from
[`bt_ordered_contrast()`](bt_ordered_contrast.md), find the infimum and supremum of
$`\sum_u T_u h_u(p)`$ over their joint support.

## Derivation

1. At fixed finite totals the sum is affine in each distinct simplex with
   all others fixed. It is a convex combination of the values at that
   simplex's vertices. Repeat for every simplex to obtain joint vertices.
2. At vertex $`v`$, `w` is the corresponding weight of a unit. Its
   lower endpoint is $`\min(w L_u,w U_u)`$, its upper the maximum.
   Zero gives zero even at an infinite bound. Add over open units, then
   minimize `lo` and maximize `hi` across vertices, taking limits for
   unbounded totals.
3. `group` joins units linked by shared allocations. Disjoint groups vary
   independently, so their respective endpoints add.

## What must not change

Use one common vertex per shared allocation. Separate optimization of
dependent terms can widen the interval.

## Decisions

None recorded

## Checks

`tests/testthat/test-structured-laws.R`.
