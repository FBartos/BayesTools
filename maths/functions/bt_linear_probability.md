<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Mixed prior law at a contrast threshold

Evaluates a coefficient contrast before effect multipliers.

| | |
| --- | --- |
| Function | `bt_linear_probability()` in [R/linear-probability.R](../../R/linear-probability.R) |
| Refers to | [`.convolve_pair()`](dot-convolve_pair.md), [`.linear_projection_plan()`](dot-linear_projection_plan.md), [`.linear_states()`](dot-linear_states.md), [`bt_linear_coordinates()`](bt_linear_coordinates.md), [`bt_linear_law()`](bt_linear_law.md), [`bt_on_bounds()`](bt_on_bounds.md) |
| Referred to by | [`.convolve_pair()`](dot-convolve_pair.md), [`.ordered_linear_probability()`](dot-ordered_linear_probability.md), [`.simulate_budget_contrast()`](dot-simulate_budget_contrast.md), [`bt_linear_coordinates()`](bt_linear_coordinates.md), [`bt_linear_density()`](bt_linear_density.md), [`bt_linear_partition()`](bt_linear_partition.md) |
| Name also occurs in | `bt_effect_probability()`, `bt_linear_density()` |

## Model and estimand of the prior contrast

Let $`G`$ be the joint gates, $`K`$ the mixture choices, and
$`X`$ the coefficients under the selected open and null laws.
For $`T=w^\top X`$ given inclusion event $`E`$, return the
continuous density, both strict tail probabilities and the point mass at $`t`$.

## Derivation

1. [`.linear_states()`](dot-linear_states.md) conditions the gates. For surviving random ordered
   increments, [`.linear_projection_plan()`](dot-linear_projection_plan.md) groups terms by shared simplex.
   Otherwise [`bt_linear_coordinates()`](bt_linear_coordinates.md) supplies scalar laws and scale owners.
2. `.reduce_linear_component()` sets `offset` to the sum of fixed terms.
   Combine unrestricted normals as in [`bt_linear_law()`](bt_linear_law.md). For terms
   $`s_j Z_j/\sqrt{V/\nu}`$ with independent standard normals and
   the same independent $`V\sim\chi^2_\nu`$, condition on $`V`$.
   The weighted numerator has variance $`\sum_j(w_js_j)^2`$, giving
   one Student variable with its square root as scale.
3. A fixed branch contributes three indicators after [`bt_on_bounds()`](bt_on_bounds.md)
   and no density. Use `.single_law_probability()` for one independent
   term and [`.convolve_pair()`](dot-convolve_pair.md) for two. The scalar route refuses more
   than two independent continuous terms after reduction. For each
   field average first over `case` and then over `states`.
   $`H(t\mid E)=\sum_g P(g\mid E)\sum_k P(k\mid g)H_{gk}(t)`$.

## What must not change

Shared scales induce dependence. Keep probability at the threshold separate from both strict tails.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-hypotheses.R`
* `tests/testthat/test-ordinates.R`
* `tests/testthat/test-shared-g.R`
