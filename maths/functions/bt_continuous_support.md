<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Connected support of a continuous contrast

Supplies reflection limits for density estimates of coefficients or effects.

| | |
| --- | --- |
| Function | `bt_continuous_support()` in [R/linear.R](../../R/linear.R) |
| Refers to | [`.budget_range()`](dot-budget_range.md), [`.linear_states()`](dot-linear_states.md), [`.structured_limits()`](dot-structured_limits.md), [`bt_on_bounds()`](bt_on_bounds.md) |
| Referred to by | [`.structured_limits()`](dot-structured_limits.md), [`bt_affine()`](bt_affine.md) |
| Name also occurs in | none |

## Model and estimand of continuous support

For the selected prior of $`T=w^\top X`$, or its counterpart with
multipliers, take the closed support of the continuous part. With `at`,
return the connected interval containing that point.

## Derivation

**Step 1.** In each eligible state of [`.linear_states()`](dot-linear_states.md), expand mixtures. For
independent coordinates with bounds $`[l_j,u_j]`$, add intervals
to the joint bounds from [`.structured_limits()`](dot-structured_limits.md).

```math
[L,U]=[L_0,U_0]+\sum_j [\min(w_j l_j,w_j u_j),\max(w_j l_j,w_j u_j)].
```

`.linear_limits()` skips zero weights. `bt_add_constants()` treats near cancellation
within $`10^{-12}`$ times the added term as zero. [`.budget_range()`](dot-budget_range.md) gives the
joint bounds of the coordinates of a divided total.

**Step 2.** For `effects`, `.effect_parts()` gives weights $`a+sb`$ and shift
$`sd`$ at multiplier $`s`$. For each fixed realization the sum
is affine in $`s`$, so extrema occur at its bounds. Include the
projection of zero onto that range and use slope signs for infinite ends.

**Step 3.** `.connected_support()` discards singleton intervals, sorts on lower ends
and merges intervals that meet within $`10^{-12}`$ times the largest
absolute finite end. Select with [`bt_on_bounds()`](bt_on_bounds.md) or require one interval.
Without `connected` return the outer ends of all intervals.

## What must not change

An isolated point cannot widen the range used for smoothing.

## Decisions

None recorded

## Checks

* `tests/testthat/test-term-identity.R`
* `tests/testthat/test-structured-laws.R`
* `tests/testthat/test-ordinates.R`
