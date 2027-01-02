<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Scalar correlation slice

| | |
| --- | --- |
| Function | `bt::ReducedSampler::correlation_slice()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::budget::slice()`](bt__budget__slice.md) |
| Referred to by | none |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of scalar correlation slice

Given the remaining coordinates, `density` is the conditional log density in the
graph correlation coordinate.

## Derivation

1. Call [`budget::slice()`](bt__budget__slice.md) with width no larger than the support span. During
   adaptation update the width from three times the absolute move.

## What must not change

Use one fixed width for the entire slice.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
