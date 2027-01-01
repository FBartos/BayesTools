<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Other direct coefficient priors

| | |
| --- | --- |
| Function | `.sampler_direct()` in [R/gaussian-sampler.R](../../R/gaussian-sampler.R) |
| Refers to | [`.sampler_columns()`](dot-sampler_columns.md), [`bt::ReducedSampler::coefficient()`](bt__ReducedSampler__coefficient.md) |
| Referred to by | [`bt_gaussian_sampler()`](bt_gaussian_sampler.md) |
| Name also occurs in | `bt_gaussian_sampler()` |

## Model and estimand of other direct coefficient priors

For an ungated coefficient with a single direct prior site, the conditional density
is its own prior times the Gaussian likelihood with other coefficients fixed.

## Derivation

1. Remove aliases and unsupported sites, then record the primitive and multiplier
   via [`.sampler_columns()`](dot-sampler_columns.md) for [`ReducedSampler::coefficient()`](bt__ReducedSampler__coefficient.md).

## What must not change

Do not claim a shared node or a gated alternative in isolation.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
