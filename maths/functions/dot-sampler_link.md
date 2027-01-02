<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Links of scalar coefficients

| | |
| --- | --- |
| Function | `.sampler_link()` in [R/gaussian-sampler.R](../../R/gaussian-sampler.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.sampler_linked()`, `.sampler_multipliers()` |

## Model and estimand of links of scalar coefficients

A scalar can enter a predictor as its log, its log odds or the log of its excess
above one.

## Derivation

1. Extract the prior ID and assign the corresponding link code. The inverse
   functions are exponential, inverse logit and one plus exponential.

## What must not change

Keep the shift inside the logarithm.

## Decisions

None recorded

## Checks

`tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
