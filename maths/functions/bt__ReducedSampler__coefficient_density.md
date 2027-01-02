<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior of a linked coefficient

| | |
| --- | --- |
| Function | `bt::ReducedSampler::coefficient_density()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::log_density_at()`](bt__ReducedSampler__log_density_at.md) |
| Referred to by | [`.sampler_linked()`](dot-sampler_linked.md), [`bt::ReducedSampler::coefficient()`](bt__ReducedSampler__coefficient.md), [`bt::ReducedSampler::coefficient_slices()`](bt__ReducedSampler__coefficient_slices.md) |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of prior of a linked coefficient

Let `at` be a direct or linked coefficient before its constant multiplier. Its
primitive has the prior used by [`log_density_at()`](bt__ReducedSampler__log_density_at.md).

## Derivation

1. Evaluate that prior at `own.inverse(at)` and add the log absolute derivative of
   the inverse link from `own.log_slope`.

## What must not change

No slope adjustment is needed for an identity link.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
