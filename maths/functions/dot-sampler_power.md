<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Exponent of a scale primitive

| | |
| --- | --- |
| Function | `.sampler_power()` in [R/gaussian-sampler.R](../../R/gaussian-sampler.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.sampler_linked()`, `.sampler_normal()`, `.sampler_positive()`, `.sampler_spreads()`, `bt_gaussian_sampler()` |

## Model and estimand of exponent of a scale primitive

Represent a positive scale as a constant times a power of its primitive.

## Derivation

1. Inverting a Gamma variable gives exponent minus one. Inverting the square root of
   a chi-square variable gives minus one half. Direct scales use one.

## What must not change

Use the same power when evaluating the log density and writing the coordinate.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
