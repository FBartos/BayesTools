<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Allocations as normal scales

| | |
| --- | --- |
| Function | `bt::ReducedSampler::read_cells()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of allocations as normal scales

At fixed budget amounts, a normal or Laplace cell uses the square root of its
allocated variance as a scale.

## Derivation

1. Set the log scale to half the logarithm of `f` or `h` and reset the common log
   multiplier to zero.

## What must not change

The common multiplier must not count changes already included in the amounts.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
