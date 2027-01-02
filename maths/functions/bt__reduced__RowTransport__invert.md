<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Inverse row transport

| | |
| --- | --- |
| Function | `bt::reduced::RowTransport::invert()` in [src/nested_intercepts.h](../../src/nested_intercepts.h) |
| Refers to | [`bt::reduced::RowTransport::warp()`](bt__reduced__RowTransport__warp.md) |
| Referred to by | none |
| Name also occurs in | `src/budget_sweep.h`, `src/nested_intercepts.h`, `src/reduced-sampler.cpp`, `src/samplers.cpp` |

## Model and estimand of inverse row transport

At fixed row parameters, recover the residual `a` from an innovation `x` under the
strictly increasing map of [`RowTransport::warp()`](bt__reduced__RowTransport__warp.md).

## Derivation

1. Standardize to `z` by subtracting the mode and dividing by the scale. Beyond the
   joins solve the linear equations with slopes $`1\pm6c`$.
2. Inside, solve $`ca^2+a=z-2c`$. Rationalizing the root continuous at zero gives
   $`2(z-2c)/(1+\sqrt{1+4c(z-2c)})`$.

## What must not change

Use the same mode, scale and skew for evaluation and inversion, including the
zero-loading identity.

## Decisions

None recorded

## Checks

`maths/checks/variance-components.py` and
`glmmBMA/tests/testthat/test-component-anchors.R`.
