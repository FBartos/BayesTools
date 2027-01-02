<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Declared random correlations

| | |
| --- | --- |
| Function | `.sampler_correlations()` in [R/gaussian-sampler.R](../../R/gaussian-sampler.R) |
| Refers to | [`bt::ReducedSampler::correlation_with_sd()`](bt__ReducedSampler__correlation_with_sd.md) |
| Referred to by | none |
| Name also occurs in | `bt_gaussian_sampler()` |

## Model and estimand of declared random correlations

A correlation changes the directions of loading rows while their norms describe the
marginal SDs. For integrated Gaussian rows a joint scale move requires ownership of
all these norms.

## Derivation

1. Identify the factor entries and the budget unit or collection of separate scales
   covering them. Require a direct primitive.
2. With explicit effects a correlation can move by itself. With integrated effects
   and a residual SD, record the covered rows for [`correlation_with_sd()`](bt__ReducedSampler__correlation_with_sd.md).

## What must not change

Keep correlations with a separate sampler when the proposed scale move cannot
restore all loading rows.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
