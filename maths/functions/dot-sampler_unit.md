<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Unit of a scale primitive

| | |
| --- | --- |
| Function | `.sampler_unit()` in [R/gaussian-sampler.R](../../R/gaussian-sampler.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.sampler_linked()`, `.sampler_normal()`, `.sampler_spreads()` |

## Model and estimand of unit of a scale primitive

A beta prime scale with parameters $`\alpha,\beta,s`$ is defined using a scaled
ratio of independent gamma variates.

## Derivation

1. The F primitive divides its two terms by their shapes. Multiply by
   $`s\alpha/\beta`$ to recover the specified scale. Other primitive scales need
   unit multiplier.

## What must not change

Apply this multiplier only once.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
