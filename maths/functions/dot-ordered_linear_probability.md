<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Average an ordered contrast over gates and mixture components

Used by [`bt_linear_density()`](bt_linear_density.md) and [`bt_linear_probability()`](bt_linear_probability.md).

| | |
| --- | --- |
| Function | `.ordered_linear_probability()` in [R/ordered-probability.R](../../R/ordered-probability.R) |
| Refers to | [`.linear_projection_plan()`](dot-linear_projection_plan.md), [`.ordered_eval_component()`](dot-ordered_eval_component.md), [`bt_components()`](bt_components.md), [`bt_linear_density()`](bt_linear_density.md), [`bt_linear_probability()`](bt_linear_probability.md) |
| Referred to by | [`.linear_projection_plan()`](dot-linear_projection_plan.md), [`.ordered_eval_component()`](dot-ordered_eval_component.md), [`bt_linear_density()`](bt_linear_density.md) |
| Name also occurs in | `bt_linear_density()`, `bt_linear_probability()` |

## Model and estimand of an ordered mixture

For the prior contrast $`L=M+\sum_j T_j c_j^\top W_{g(j)}`$, each
$`W_g`$ is a Dirichlet allocation shared by its group. Conditional
on the selected event $`E`$, find the continuous density, probability
below, probability above and mass at each $`x`$.

## Derivation

**Step 1.** For gate row $`j`$, `on` selects the prior or null of each scalar
and total. [`bt_components()`](bt_components.md) expands their joint law into cases
$`k`$ of mass $`p_{k|j}`$.

**Step 2.** [`.ordered_eval_component()`](dot-ordered_eval_component.md) returns the four quantities $`D_{jk}(x)`$
in one case. Total probability gives `out`,

```math
D(x)=\sum_j P(j\mid E)\sum_k p_{k|j}D_{jk}(x).
```

## What must not change

Use the joint gate mass once and keep the original continuous mass
in the density.

## Decisions

None recorded

## Checks

`tests/testthat/test-ordinates.R` and `tests/testthat/test-maths-contrasts.R`.
