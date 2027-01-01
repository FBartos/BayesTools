<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Single coefficient given innovations

| | |
| --- | --- |
| Function | `bt::ReducedSampler::coefficient_slices()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::coefficient_density()`](bt__ReducedSampler__coefficient_density.md) |
| Referred to by | none |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of single coefficient given innovations

At fixed innovations and remaining coordinates the predictor is affine along a
scalar coefficient or its declared link coordinate.

## Derivation

1. Obtain `slope` by scaling its column or differencing the joint linear map at two
   primitive values. Compute the working curvature $`\sum_i w_i\,\mathrm{slope}_i^2`$ to set the slice width.
2. For each candidate evaluate [`coefficient_density()`](bt__ReducedSampler__coefficient_density.md) and the full likelihood at
   the translated predictor. Invert the link after sampling.

## What must not change

The approximation sets the width only. A correlated coordinate can move several
design columns.

## Decisions

None recorded

## Checks

`tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
