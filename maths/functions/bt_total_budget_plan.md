<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional densities along a line through a divided total

| | |
| --- | --- |
| Function | `bt_total_budget_plan()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`bt_ordinate()`](bt_ordinate.md), [`bt_total_budget()`](bt_total_budget.md), [`bt_total_budget_density()`](bt_total_budget_density.md), [`bt_total_budget_line()`](bt_total_budget_line.md) |
| Referred to by | [`bt_total_budget_polar()`](bt_total_budget_polar.md) |
| Name also occurs in | none |

## Model and estimand of a conditional density along a line

For a quantity $`x`$ whose replacement by $`x'`$ moves the coordinates of
[`bt_total_budget()`](bt_total_budget.md) by $`(x'-x)`$ times a direction, return the kernel of its
posterior given the other coordinates of the draw for [`bt_ordinate()`](bt_ordinate.md).

## Derivation

1. The kernel is the joint prior density of [`bt_total_budget_density()`](bt_total_budget_density.md) at the moved
   coordinates times all other factors (`log_kernel`). The direction is
   fixed, so that the change of coordinates has a constant Jacobian.
2. With the center $`a`$ and scale $`b`$ of [`bt_total_budget_line()`](bt_total_budget_line.md),
   integrate over $`u=\operatorname{asinh}((x'-a)/b)`$. Then
   $`dx'/du=b\cosh u`$ (`log_slope`) multiplies the kernel, and
   its inverse returns the density of $`x'`$.
3. The center and the scale differ between the draws, as with the variance that the
   terms explain, or with the unit variance. No proposal with a common
   spread follows them, so that IWMDE uses the normalized conditional density.
4. Rows with an exact normal law or without a scale stay in $`x'`$. They are a
   stratum of their own.
5. `stratum` separates models whose densities have different scales. A model
   with few draws can have most of the density at a value, which the
   precision of the other models does not show.

## What must not change

The states of the gates and the coordinates that the direction does not move
stay those of the draw. Values further than $`10^5`$ scales away are taken to
have no density.

## Decisions

None recorded

## Checks

`tests/testthat/test-total-budget.R`
