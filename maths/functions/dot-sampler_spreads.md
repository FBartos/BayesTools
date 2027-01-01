<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Random SDs outside the budget

| | |
| --- | --- |
| Function | `.sampler_spreads()` in [R/gaussian-sampler.R](../../R/gaussian-sampler.R) |
| Refers to | [`.sampler_rows()`](dot-sampler_rows.md), [`bt::ReducedSampler::own_log()`](bt__ReducedSampler__own_log.md) |
| Referred to by | none |
| Name also occurs in | `bt_gaussian_sampler()` |

## Model and estimand of random SDs outside the budget

An independent group SD scales specified rows of a covariance factor and may vanish
under a point-null gate. Its alternative is a positive primitive raised to a known
power times a multiplier.

## Derivation

1. Map the rows by [`.sampler_rows()`](dot-sampler_rows.md) and identify direct, inverse or scaled priors.
   For a gated SD claim the alternative node and record the gate.
2. Record the factor and `raw` flag so that [`own_log()`](bt__ReducedSampler__own_log.md) converts between physical
   units and residual units.

## What must not change

Scale every row exactly once and keep a gated prior live when its loading vanishes.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
