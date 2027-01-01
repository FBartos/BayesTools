<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Coefficient multipliers outside the budget

| | |
| --- | --- |
| Function | `.sampler_multipliers()` in [R/gaussian-sampler.R](../../R/gaussian-sampler.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `bt_gaussian_sampler()` |

## Model and estimand of coefficient multipliers outside the budget

A physical design coefficient can equal its primitive times a constant or the
residual SD, or the declared link of a scalar.

## Derivation

1. Resolve the free IDs against the declared modifiers. Retain numeric multipliers,
   links and the residual SD for the appropriate coefficient updates.

## What must not change

A distinct varying parameter cannot be treated as a constant factor.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
