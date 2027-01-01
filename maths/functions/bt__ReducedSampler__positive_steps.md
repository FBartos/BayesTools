<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Positive scalar conditional

| | |
| --- | --- |
| Function | `bt::ReducedSampler::positive_steps()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::log_density()`](bt__ReducedSampler__log_density.md) |
| Referred to by | [`.sampler_positive()`](dot-sampler_positive.md) |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of positive scalar conditional

Given the linear predictors and remaining parameters, a positive scalar is a power
of its graph coordinate. Target its prior times the full row likelihood.

## Derivation

1. Slice its logarithm `u` using [`ReducedSampler::log_density()`](bt__ReducedSampler__log_density.md) for the transformed
   prior and `target.sum` at the proposed scalar.
2. Write the inverse power transform and keep the accepted value in the row target.

## What must not change

Refresh each scalar before the next conditional.

## Decisions

None recorded

## Checks

`tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
