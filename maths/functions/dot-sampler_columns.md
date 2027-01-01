<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Normalized design columns

| | |
| --- | --- |
| Function | `.sampler_columns()` in [R/gaussian-sampler.R](../../R/gaussian-sampler.R) |
| Refers to | none |
| Referred to by | [`.sampler_direct()`](dot-sampler_direct.md) |
| Name also occurs in | `.sampler_direct()`, `.sampler_normal()` |

## Model and estimand of normalized design columns

For coefficients outside the budget, the reduced likelihood uses physical
coefficients divided by the residual SD.

## Derivation

1. Record each design index and graph position. A numeric multiplier acts in
   physical units. A multiplier equal to the residual SD cancels in standardized
   coordinates.

## What must not change

Retain the sign of a numeric multiplier.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
