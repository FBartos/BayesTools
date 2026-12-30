<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior cells and point states of an ordered contrast

Used by [`bt_linear_partition()`](bt_linear_partition.md) for joint evaluation of contrasts at atoms.

| | |
| --- | --- |
| Function | `.ordered_linear_partition()` in [R/ordered-probability.R](../../R/ordered-probability.R) |
| Uses | `.deterministic_law_location()`, `.exact_dot_vec()`, [`.linear_projection_plan()`](dot-linear_projection_plan.md), [`.ordered_eval_component()`](dot-ordered_eval_component.md), `.ordinate_error()`, [`bt_components()`](bt_components.md), [`bt_linear_coordinates()`](bt_linear_coordinates.md), [`bt_on_bounds()`](bt_on_bounds.md), [`bt_partition_cells()`](bt_partition_cells.md) |
| Used by | [`bt_linear_partition()`](bt_linear_partition.md) |

## Model and estimand of a prior partition

For the selected gate population and ordered contrast
$`L=M+\sum_j T_j c_j^\top W_{g(j)}`$ with common Dirichlet shares
within each group, partition its law into open intervals separated by
thresholds $`x_1<\cdots<x_m`$ and their singleton masses. Optionally
retain each deterministic state and its probability separately.

## Derivation

**Step 1.** In each gate and mixture case let $`B_i,A_i,R_i`$ denote probabilities
below, at and above $`x_i`$. The outer cells are $`B_1,R_m`$.
[`bt_partition_cells()`](bt_partition_cells.md) uses the smaller tail for each inner interval,

```math
P(x_i<L<x_{i+1})=B_{i+1}-B_i-A_i=R_i-R_{i+1}-A_{i+1}.
```

Without thresholds the single cell has probability one.

**Step 2.** A point case uses its offset aligned by [`bt_on_bounds()`](bt_on_bounds.md), or goes
into `atoms` with the coordinate `locations`. For `eval_weights`
sum the fixed contributions by owner. Since shares sum to one, a
vector `c_fix` constant across all increments contributes its common
entry. Refuse an unresolved random contribution.

**Step 3.** Multiply the cells or point state by `wt`, the gate probability
times the case probability. Sum cells only after differencing.

## What must not change

Separate atoms keep their joint coordinates. Removing them leaves
unconditional cell masses within the selected population.

## Decisions

None recorded

## Checks

`tests/testthat/test-ordinates.R` and `tests/testthat/test-maths-t9.R`.
