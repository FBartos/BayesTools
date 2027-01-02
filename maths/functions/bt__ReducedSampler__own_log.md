<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Relative random effect scale

| | |
| --- | --- |
| Function | `bt::ReducedSampler::own_log()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | [`.sampler_spreads()`](dot-sampler_spreads.md) |
| Name also occurs in | `src/reduced-sampler.cpp`, `src/row_updates.h` |

## Model and estimand of relative random effect scale

A relative SD is the product of a factor and the powered primitive, divided by
residual `sd` for a physical prior.

## Derivation

1. Subtract the log factor from `at`. Restore the log residual SD only for a raw
   parameter.

## What must not change

The multiplier is applied once.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
