<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint component probabilities

Enumerates independent component choices for active sources.

| | |
| --- | --- |
| Function | `bt_components()` in [R/mixture.R](../../R/mixture.R) |
| Refers to | none |
| Referred to by | [`.ordered_linear_probability()`](dot-ordered_linear_probability.md), [`bt_linear_law()`](bt_linear_law.md), [`bt_mixture()`](bt_mixture.md), [`bt_prepare_plot.bt_law()`](bt_prepare_plot.bt_law.md) |
| Name also occurs in | `.linear_limits()`, `.ordered_linear_partition()`, `.ordered_linear_probability()`, `bt_density_ratio()`, `bt_law_range()`, `bt_linear_law()`, `bt_linear_partition()`, `bt_linear_probability()`, `bt_prepare_plot.bt_law()`, `bt_transform_poles()` |

## Model and estimand of the discrete prior over component tuples

Given the active laws, each independent mixture selects one component
with its declared probability. A single law has one choice of mass one.

## Derivation

1. Start `cases` with the supplied laws and unit probability.
   Appending choice $`i`$ at source $`j`$ multiplies each partial
   mass by $`\pi_{ji}`$. Thus the final probability is
   $`\prod_j\pi_{j,i_j}`$ and the sum over tuples is one.

## What must not change

Supply each participating source once. An alias makes no new choice.
Keep the limit of 16,384 cases explicit.

## Decisions

None recorded

## Checks

`tests/testthat/test-component-law.R`, `tests/testthat/test-maths-laws.R`
