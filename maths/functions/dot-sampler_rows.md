<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Covariance loading indices

| | |
| --- | --- |
| Function | `.sampler_rows()` in [R/gaussian-sampler.R](../../R/gaussian-sampler.R) |
| Refers to | [`bt_gaussian()`](bt_gaussian.md) |
| Referred to by | [`.sampler_spreads()`](dot-sampler_spreads.md) |
| Name also occurs in | `.sampler_budget()`, `.sampler_correlations()`, `.sampler_spreads()` |

## Model and estimand of covariance loading indices

In each random block the marginal SD of an axis scales one row of a lower triangular
loading factor.

## Derivation

1. A block of size $`k`$ occupies $`k(k+1)/2`$ entries. Offset into the stacked
   triangles and select each requested row across columns of decreasing length.

## What must not change

Use the same order as [`bt_gaussian()`](bt_gaussian.md), including both entries of the second row of a
slope factor.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
