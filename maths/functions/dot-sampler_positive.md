<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Scalar likelihood coordinates

| | |
| --- | --- |
| Function | `.sampler_positive()` in [R/gaussian-sampler.R](../../R/gaussian-sampler.R) |
| Refers to | [`bt::ReducedSampler::positive_steps()`](bt__ReducedSampler__positive_steps.md) |
| Referred to by | none |
| Name also occurs in | `bt_gaussian_sampler()` |

## Model and estimand of scalar likelihood coordinates

A positive parameter without its own predictor is either a direct graph node or a
known power of one node. The conditional posterior fixes all predictor coefficients.

## Derivation

1. Select ungated, unshared nodes with nonnegative support and no dependence through
   the supplied predictor expressions. Record their graph positions, scalar indices
   and powers for [`positive_steps()`](bt__ReducedSampler__positive_steps.md).

## What must not change

Do not claim a parameter whose variation also changes another predictor.

## Decisions

None recorded

## Checks

`tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
