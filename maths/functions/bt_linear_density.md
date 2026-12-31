<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior density and probabilities of a linear contrast

Evaluates one contrast at several thresholds for plots and inference.

| | |
| --- | --- |
| Function | `bt_linear_density()` in [R/ordered-probability.R](../../R/ordered-probability.R) |
| Refers to | [`.linear_projection_plan()`](dot-linear_projection_plan.md), [`.linear_states()`](dot-linear_states.md), [`.ordered_linear_probability()`](dot-ordered_linear_probability.md), [`.simulate_budget_contrast()`](dot-simulate_budget_contrast.md), [`bt_linear_probability()`](bt_linear_probability.md), [`bt_total_budget()`](bt_total_budget.md) |
| Referred to by | [`.linear_projection_plan()`](dot-linear_projection_plan.md), [`.ordered_linear_probability()`](dot-ordered_linear_probability.md), [`.simulate_budget_contrast()`](dot-simulate_budget_contrast.md) |
| Name also occurs in | `bt_effect_probability()` |

## Model and estimand of a linear prior ordinate

Let $`L=\sum_i w_i\beta_i`$ under the declared joint prior on fitted
coefficients before effect multipliers. `.event_groups()` resolves aliases
and selects the requested groups or, by default, the contributors
after cancellation. Gated point alternatives count, ungated constants
do not. With conditioning, $`E`$ requires at least one selected group
to be open. If none remain or conditioning is off, use the whole prior.
For each $`x`$, return

```math
f_{L,\mathrm{cont}\mid E}(x),\quad P(L<x\mid E),\quad P(L>x\mid E),\quad P(L=x\mid E).
```

The integral of the first quantity is the continuous probability.

## Derivation

1. [`.linear_states()`](dot-linear_states.md) retains eligible gate configurations $`j`$ with
   masses $`p_j/\sum_{k\in E}p_k`$. [`.linear_projection_plan()`](dot-linear_projection_plan.md)
   separates random ordered allocations from scalar coordinates.
2. Average component densities and probabilities with
   [`.ordered_linear_probability()`](dot-ordered_linear_probability.md) for a random allocation. Otherwise
   evaluate [`bt_linear_probability()`](bt_linear_probability.md) at each threshold.
3. [`.simulate_budget_contrast()`](dot-simulate_budget_contrast.md) gives the law of a contrast with coordinates
   of [`bt_total_budget()`](bt_total_budget.md).

## What must not change

A point contributes probability at its location and zero density.
Condition on declared inclusion, including point alternatives.

## Decisions

None recorded

## Checks

`tests/testthat/test-ordinates.R` and `tests/testthat/test-maths-contrasts.R`.
