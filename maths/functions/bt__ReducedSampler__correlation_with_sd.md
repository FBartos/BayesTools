<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint correlation and SD curve

| | |
| --- | --- |
| Function | `bt::ReducedSampler::correlation_with_sd()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::coefficient_prior()`](bt__ReducedSampler__coefficient_prior.md) |
| Referred to by | [`.sampler_correlations()`](dot-sampler_correlations.md), [`bt::ReducedSampler::correlation()`](bt__ReducedSampler__correlation.md) |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of joint correlation and SD curve

Given physical coefficients, preserve the posterior along a curve of constant
$`s^2+t^2`$ and $`t^2 c(z)`$, where $`s`$ is residual SD, $`t^2`$ is mean
marginal variance of this term and $`c(z)`$ the correlation of its first two
effects. Hold ratios of its marginal scales fixed.

## Derivation

1. At a trial coordinate set `gain` $`=c(z)/c(z')`$ and `variance`
   $`=1+(t^2/s^2)(1-\mathrm{gain})`$. Require both positive. Multiply member
   loadings by the square root of gain divided by variance and other covered
   loadings by the inverse square root of variance.
2. The absolute determinant from $`(\log s,\log t,z)`$ to the two invariants and
   $`z`$ is $`4s^2t^2|c(z)|`$. Only $`s^2`$ varies on the curve, so subtract
   twice `log_sd`.
3. Include the primitive correlation prior, transformed SD priors,
   [`coefficient_prior()`](bt__ReducedSampler__coefficient_prior.md) and the full reduced likelihood at each trial. Slice and
   restore the accepted physical coefficients.

## What must not change

Only special designs have constant likelihood along this curve. Keep the likelihood
even for nonunit weights.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
