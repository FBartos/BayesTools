<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integrated random scale update

| | |
| --- | --- |
| Function | `bt::ReducedSampler::random_parts()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::integrated()`](bt__ReducedSampler__integrated.md), [`bt::ReducedSampler::random_steps()`](bt__ReducedSampler__random_steps.md) |
| Referred to by | none |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of integrated random scale update

Given coefficients, gates and correlations, the posterior of each active random
variance uses the likelihood marginalized over the group effects.

## Derivation

1. Pass [`integrated()`](bt__ReducedSampler__integrated.md) with its scale trial resolution check to [`random_steps()`](bt__ReducedSampler__random_steps.md) in
   the requested sweep order.

## What must not change

Defer the refresh of the quadratic until the last scale change.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
