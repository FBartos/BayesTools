<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Corrected predictor sweep

| | |
| --- | --- |
| Function | `bt::ReducedSampler::approximate_update()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | [`bt::ReducedSampler::predictor_update()`](bt__ReducedSampler__predictor_update.md) |
| Name also occurs in | `src/reduced-sampler.cpp`, `src/row_updates.h` |

## Model and estimand of corrected predictor sweep

Given all other predictors, maintain the actual row posterior using a fitted
Gaussian working kernel with the same prior. The working proposal can integrate
effects, condition on innovations or condition on sums of fixed and group effects.

## Derivation

1. With integrated effects run the working sweep in either order with equal
   probability and draw new innovations from its conditional. At fixed innovations
   move their contribution into the offset. At fixed sums include the induced
   Gaussian precision and back-transform the innovations.
2. Each working kernel is reversible via the mixture with its adjoint. The reverse
   to forward proposal ratio cancels the working posterior ratio. Accept by the
   difference of `excess`, the actual log likelihood less the working one.
3. Follow with conditional coefficient, innovation, loading and gate moves. Update
   the fitted approximation only in adaptation.

## What must not change

Recompute the original predictor before each decision. Keep the previous graph on
rejection.

## Decisions

None recorded

## Checks

`tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
