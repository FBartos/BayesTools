<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reduction of a contrast over ordered increments

[`.structured_projection()`](dot-structured_projection.md) and [`.structured_limits()`](dot-structured_limits.md) use these reduced weights.

| | |
| --- | --- |
| Function | `bt_ordered_contrast()` in [R/structured-laws.R](../../R/structured-laws.R) |
| Refers to | [`.structured_limits()`](dot-structured_limits.md), [`.structured_projection()`](dot-structured_projection.md), [`prior_ordered()`](prior_ordered.md) |
| Referred to by | [`.linear_projection_plan()`](dot-linear_projection_plan.md), [`.structured_limits()`](dot-structured_limits.md), [`.structured_projection()`](dot-structured_projection.md), [`bt_linear_coordinates()`](bt_linear_coordinates.md) |
| Name also occurs in | `.linear_projection_plan()`, `.structured_limits()`, `.structured_projection()`, `bt_linear_coordinates()` |

## Model and estimand of the allocation contrast

With gated total $`t`$ and ordered shares $`p_a`$ from [`prior_ordered()`](prior_ordered.md),
express the weighted increment sum using only allocations on which it depends:

```math
w^\top\beta=t\sum_{j_1,\ldots,j_A} w_{j_1,\ldots,j_A}\prod_a p_{a,j_a}.
```

## Derivation

1. Fill missing weights with zero. Move axis $`k`$ to the rows of `rows`,
   whose columns index all remaining combinations.
2. Each new column weight is $`\sum_i p_{k,i}w_{i,j}`$. If the entries
   coincide, their common value follows from $`\sum_i p_{k,i}=1`$.
   For a fixed allocation evaluate the dot product. Otherwise keep this axis.
3. Repeat after each contraction because a different axis can become constant.
   A scalar result multiplies the total directly.

## What must not change

Keep the first axis fastest. Never divide by the total to recover shares.

## Decisions

None recorded

## Checks

`tests/testthat/test-structured-laws.R`.
