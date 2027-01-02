<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Primitive prior score

| | |
| --- | --- |
| Function | `bt::ReducedSampler::log_density_at()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | [`bt::ReducedSampler::coefficient_density()`](bt__ReducedSampler__coefficient_density.md) |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of primitive prior score

At fixed parents, a graph node has its declared prior density on its support.
Evaluate that density at `value`.

## Derivation

1. Reject values outside the open support, substitute the trial value, read its
   prior log density and restore the node.

## What must not change

Deterministic descendants needed by the likelihood require separate evaluation.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
