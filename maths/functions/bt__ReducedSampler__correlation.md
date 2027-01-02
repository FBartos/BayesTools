<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integrated correlation update

| | |
| --- | --- |
| Function | `bt::ReducedSampler::correlation()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::correlation_step()`](bt__ReducedSampler__correlation_step.md), [`bt::ReducedSampler::correlation_with_sd()`](bt__ReducedSampler__correlation_with_sd.md) |
| Referred to by | none |
| Name also occurs in | `.check_sign_free()`, `.gaussian_average_plan()`, `.long_run_variance()`, `.structured_factor()`, `bt_correlation_factor()`, `bt_covariance()`, `bt_covariance_at()`, `random_monitor()`, `src/bt_covariance_factors.h`, `src/bt_sampler_plan.h`, `src/gaussian-average.cpp`, `src/jags-console.cpp`, `src/reduced-sampler.cpp`, `src/row_updates.h` |

## Model and estimand of integrated correlation update

Given the remaining regression parameters, a free correlation affects the Gaussian
density integrated over group innovations.

## Derivation

1. When a residual SD is available outside separate predictors, first take the
   [`correlation_with_sd()`](bt__ReducedSampler__correlation_with_sd.md) step. Then take [`correlation_step()`](bt__ReducedSampler__correlation_step.md) at fixed marginal
   scales. Each preserves the conditional posterior.

## What must not change

The curve step alone need not connect all correlation values.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
