<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior cells and separated structural atoms

Supplies the prior of scalar regions and the fixed branches of effect contrasts.

| | |
| --- | --- |
| Function | `bt_linear_partition()` in [R/linear-probability.R](../../R/linear-probability.R) |
| Uses | [`.convolve_pair()`](dot-convolve_pair.md), `.deterministic_law_location()`, `.exact_dot_vec()`, [`.linear_projection_plan()`](dot-linear_projection_plan.md), [`.linear_states()`](dot-linear_states.md), `.model_stop()`, [`.ordered_linear_partition()`](dot-ordered_linear_partition.md), `.ordinate_error()`, `.reduce_linear_component()`, `.single_law_probability()`, [`bt_components()`](bt_components.md), [`bt_linear_coordinates()`](bt_linear_coordinates.md), [`bt_on_bounds()`](bt_on_bounds.md), [`bt_partition_cells()`](bt_partition_cells.md) |
| Used by | [`bt_effect_probability()`](bt_effect_probability.md) |

## Model and estimand of contrast cells

For $`T=w^\top X`$ under the selected prior of [`bt_linear_probability()`](bt_linear_probability.md),
compute $`P(T\in C\mid E)`$ for each open interval and singleton
defined by `thresholds`. Optionally keep the discrete part as a list of states.

## Derivation

1. For gate row $`g`$ and mixture choice $`k`$, `wt` is
   $`P(g\mid E)P(k\mid g)`$. Reduce each branch before differencing
   tails via [`bt_partition_cells()`](bt_partition_cells.md). Add `wt` times its cell vector
   to `mass`. Ordered projections use the same partition on their joint law.
2. For a fixed branch at $`x_{gk}`$, assign its whole weight to the
   cell of $`w^\top x_{gk}`$ or save the state separately.
   For each `eval_weights` vector $`v`$, return $`v^\top x_{gk}`$.
   `.deterministic_law_location()` requires agreement across remaining
   positive-mass choices when another coordinate is needed.

## What must not change

Separated continuous cells retain their original mass. Do not normalize them to one.

## Decisions

None recorded

## Checks

* `tests/testthat/test-ordinates.R`
* `tests/testthat/test-maths-t8.R`
