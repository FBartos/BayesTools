<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Marginal relative standard deviations

| | |
| --- | --- |
| Function | `bt::ReducedSampler::Factor::norms()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `src/effect-moves.cpp`, `src/reduced-sampler.cpp` |

## Model and estimand of marginal relative standard deviations

For loading factor $`A`$, independent standard innovations give relative
covariance $`AA^\top`$.

## Derivation

1. Sum the squares of the lower triangle entries in each row and take square roots.

## What must not change

Use the row index even though entries are stored by column.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
