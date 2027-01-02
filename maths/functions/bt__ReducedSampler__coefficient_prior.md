<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Fixed physical coefficient prior

| | |
| --- | --- |
| Function | `bt::ReducedSampler::coefficient_prior()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::budget::log_parts()`](bt__budget__log_parts.md) |
| Referred to by | [`bt::ReducedSampler::correlation_with_sd()`](bt__ReducedSampler__correlation_with_sd.md), [`bt::ReducedSampler::scale()`](bt__ReducedSampler__scale.md) |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of fixed physical coefficient prior

Change the residual SD to $`s'`$ while fixing physical coefficients. Score their
prior in the new standardized representation.

## Derivation

1. Use `rescaled` for the normal block. A fixed directional variance must change by
   $`(s/s')^2`$. Translation in its logarithm has unit Jacobian. Evaluate
   [`log_parts()`](bt__budget__log_parts.md) jointly.
2. For a separate prior in residual units evaluate the primitive at the new
   standardized value and include $`-\log s'`$ from changing the physical
   coordinate back to that primitive.

## What must not change

Keep closed amounts in the prior. Coefficients already in physical units need no
scale Jacobian.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
