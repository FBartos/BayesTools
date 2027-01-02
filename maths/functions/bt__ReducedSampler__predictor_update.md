<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# One distributional predictor

| | |
| --- | --- |
| Function | `bt::ReducedSampler::predictor_update()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::approximate_update()`](bt__ReducedSampler__approximate_update.md), [`bt::ReducedSampler::gaussian_update()`](bt__ReducedSampler__gaussian_update.md), [`bt_rows()`](bt_rows.md) |
| Referred to by | [`bt::ReducedSampler::update()`](bt__ReducedSampler__update.md) |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of one distributional predictor

Condition on the values of all other predictors in [`bt_rows()`](bt_rows.md) and update
coefficients, innovations and the assigned scalar parameters.

## Derivation

1. Gather the other row parameters into `target` and extract this predictor as
   `eta`. For an averaged scale its exponential supplies the residual unit.
2. Apply [`gaussian_update()`](bt__ReducedSampler__gaussian_update.md) when conditionally quadratic or [`approximate_update()`](bt__ReducedSampler__approximate_update.md)
   otherwise. Follow with the assigned threshold and positive scalar updates.

## What must not change

Each update sees the values accepted by its predecessors. Another predictor cannot
change through these coordinates.

## Decisions

None recorded

## Checks

`tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
