<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Limit of the prior density at zero in a divided total

| | |
| --- | --- |
| Function | `.budget_density_at_zero()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`.budget_factor()`](dot-budget_factor.md), [`.realized_total_density()`](dot-realized_total_density.md) |
| Referred to by | none |
| Name also occurs in | `.budget_law_evaluate()` |

## Model and estimand of the prior density at zero

The limit of $`f_Y(y)`$ of [`.budget_factor()`](dot-budget_factor.md) for $`y\to0`$.

## Derivation

1. A factor with density proportional to $`x^{a-1}`$ at zero has order
   $`a`$. The root of a share of order $`a`$ has order $`2a`$. One component
   of a uniform direction in several dimensions has order one.
2. A product of independent factors has the smallest order. Two factors with
   the same smallest order add a factor $`\log(1/y)`$.
3. So the density is zero for a smallest order above one, infinite below
   one or if several factors have order one, and otherwise finite.
   Such a limit has a closed form if $`T`$ is the factor of order one.
   If a share or a direction is, the value is missing, except for the realized total without
   sure terms ([`.realized_total_density()`](dot-realized_total_density.md)).
4. If $`T`$ is the factor of order one, the limit is
   $`f_T(0)\mathrm E|Q|^{-1}`$. If $`Q`$ has both signs, only half of the
   draws contribute on each side of zero, and the mean of both limits is returned.
5. The realized total under removal is small if $`T`$ is, or if $`1-R`$ and the part
   $`X`$ of the open terms both are. The orders of these two add up. Without an open term
   $`X`$ is zero.

## What must not change

An infinite density is not a missing one. Point tests at zero depend on it.

## Decisions

None recorded

## Checks

`tests/testthat/test-total-budget.R`
