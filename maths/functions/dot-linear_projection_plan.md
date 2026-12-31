<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Ordered contributions to a prior contrast

Used by [`bt_linear_density()`](bt_linear_density.md) and the probability and partition functions.

| | |
| --- | --- |
| Function | `.linear_projection_plan()` in [R/ordered-simplex.R](../../R/ordered-simplex.R) |
| Refers to | [`.ordered_linear_probability()`](dot-ordered_linear_probability.md), [`bt_linear_density()`](bt_linear_density.md), [`bt_ordered_contrast()`](bt_ordered_contrast.md), [`prior_ordered()`](prior_ordered.md) |
| Referred to by | [`.ordered_linear_partition()`](dot-ordered_linear_partition.md), [`.ordered_linear_probability()`](dot-ordered_linear_probability.md), [`bt_linear_density()`](bt_linear_density.md), [`bt_linear_probability()`](bt_linear_probability.md) |
| Name also occurs in | `.ordered_linear_partition()`, `bt_linear_density()`, `bt_linear_partition()`, `bt_linear_probability()` |

## Model and estimand of an ordered contrast

Under [`prior_ordered()`](prior_ordered.md) each slice has a signed total $`T_j`$.
Its increments are $`T_j W_{ji}`$ with fixed or Dirichlet fractions
summing to one. A level adds the increments through that level, starting
at zero for cumulative coding or including the first increment for
cumulative-levels coding. Across ordered factors an increment uses the
product of the corresponding fractions. The target is the prior law
of the weighted sum of fitted coordinates, conditional on the requested
inclusion event. A closed gate sets its ordered effect to zero.

## Derivation

**Step 1.** Fold aliases and drop zero weights. For level weights $`b_l`$,
exchanging the sums gives increment weights $`c_i=\sum_{l\ge i}b_l`$
when increment $`i`$ reaches level $`i`$. The plan receives
weights already expressed on fitted coordinates.

**Step 2.** [`bt_ordered_contrast()`](bt_ordered_contrast.md) sums each fixed axis against its fractions.
A constant coefficient along an axis factors out since the shares sum
to one. With at most one random axis left per slice the result is

```math
L=M+\sum_j T_j c_j^\top W_{g(j)},
```

where `scalar` represents $`M`$, including totals with no remaining
axis. `rand_units` stores each remaining `c_vec` and total.

**Step 3.** Group by allocation owner `split` in `ordered_groups`. Independent
allocations have distinct owners. Gates and mixture laws are indexed
by scalar and total IDs for [`.ordered_linear_probability()`](dot-ordered_linear_probability.md).

## What must not change

All slices of one owner use the same draw. A second unresolved axis
within a slice causes a refusal.

## Decisions

None recorded

## Checks

`tests/testthat/test-ordinates.R` and `tests/testthat/test-maths-contrasts.R`.
