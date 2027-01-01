<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Predictor from innovations

| | |
| --- | --- |
| Function | `bt::ReducedSampler::predict()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::reduced::linear_predictor()`](bt__reduced__linear_predictor.md) |
| Referred to by | none |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of predictor from innovations

For the separate predictor with unit reference scale, group innovations `z` are
independent standard normals before observing the data.

## Derivation

1. [`linear_predictor()`](bt__reduced__linear_predictor.md) adds the offset, the fixed design times `e` and the grouped
   design times the loaded innovations.

## What must not change

Use the actual factor, including zero rows.

## Decisions

None recorded

## Checks

`tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
