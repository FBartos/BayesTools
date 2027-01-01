<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Common budget rescaling

| | |
| --- | --- |
| Function | `bt::ReducedSampler::rescales()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of common budget rescaling

The scale of all cell variances is a single coordinate of the normal block when all
fixed allocations are cell scales.

## Derivation

1. Use the common cell scale alone in that case. If directional coordinates also
   exist or there are no cells, retain the budget rescaling step.

## What must not change

Cell scales and lengths of directional coefficients use different coordinates.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
