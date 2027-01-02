<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Realized predictor in the row graph

`btpredict` supplies one parameter of [`.rows_code()`](dot-rows_code.md).

| | |
| --- | --- |
| Function | `bt::rows::Predict::evaluate()` in [src/row_nodes.h](../../src/row_nodes.h) |
| Refers to | [`.rows_code()`](dot-rows_code.md), [`bt::reduced::linear_predictor()`](bt__reduced__linear_predictor.md), [`bt_rows()`](bt_rows.md) |
| Referred to by | none |
| Name also occurs in | `.smooth_bind()`, `.transform_bind()`, `.transform_values()`, `bt_averaged_loglik()`, `bt_covariance_at()`, `bt_gaussian_inclusion()`, `bt_gaussian_ordinate()`, `bt_group_loglik()`, `bt_hypothesis()`, `bt_linear_probability()`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/jags-target.cpp`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_nodes.h`, `src/samplers.cpp` |

## Model and estimand of the JAGS predictor vector

Given coefficients, loadings and innovations in [`bt_rows()`](bt_rows.md), return
the length-$`n`$ predictor on the link scale, including the offset.
Fitting and replay use the same function.

## Derivation

1. Read the packed design from `arg[4]`. Pass the coefficients, unit,
   stacked factors and innovations (`arg[0]` through `arg[3]`) to
   [`bt::reduced::linear_predictor()`](bt__reduced__linear_predictor.md) for the group expansion.
2. Copy `eta` in observation order. [`.rows_code()`](dot-rows_code.md) stacks these vectors
   by predictor before the family applies its links.

## What must not change

Only the random contribution takes the unit `sd`. A placeholder
effect for an empty design contributes nothing.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-maths-row-gates.R`
