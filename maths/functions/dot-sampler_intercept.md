<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Direct normal intercept

| | |
| --- | --- |
| Function | `.sampler_intercept()` in [R/gaussian-sampler.R](../../R/gaussian-sampler.R) |
| Refers to | [`.sampler_normal()`](dot-sampler_normal.md) |
| Referred to by | [`.sampler_components()`](dot-sampler_components.md) |
| Name also occurs in | `.sampler_components()`, `bt_gaussian_sampler()` |

## Model and estimand of direct normal intercept

The Bernoulli and dispersion proposals change an ungated intercept on the predictor
scale under its actual normal prior.

## Derivation

1. Require one normal coordinate mapped directly to the first column with unit
   multiplier, no innovation or gate, and an all-ones design column.
   [`.sampler_normal()`](dot-sampler_normal.md) has already checked the support.

## What must not change

An intercept expressed through a scale or another link would require a different
proposal density.

## Decisions

None recorded

## Checks

`maths/checks/variance-components.py` and
`tests/testthat/test-variance-components.R`.
