<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Committing the Gaussian state

| | |
| --- | --- |
| Function | `bt::ReducedSampler::write()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::encode()`](bt__ReducedSampler__encode.md), [`bt::ReducedSampler::read()`](bt__ReducedSampler__read.md) |
| Referred to by | none |
| Name also occurs in | `bt_correlation_factor()`, `src/budget_sweep.h`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/reduced-sampler.cpp`, `src/row_updates.h` |

## Model and estimand of committing the Gaussian state

Given an updated `Position`, return one coherent posterior state in the graph
coordinates read by [`ReducedSampler::read()`](bt__ReducedSampler__read.md).

## Derivation

1. Call [`ReducedSampler::encode()`](bt__ReducedSampler__encode.md). Convert the component fractions to suffix ratios
   and record each gate. Invert all remaining coefficient and scale maps.
2. Check that the allocation decodes before changing the graph. Verify its
   coefficients and loadings against the sampler state.

## What must not change

A failed encoding leaves the previous graph in use. Gate changes alone must not
erase a share.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
