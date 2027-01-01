<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Coefficient priors under each gate state

Supplies the prior terms of [`.configuration_laws()`](dot-configuration_laws.md).

| | |
| --- | --- |
| Function | `.conditional_priors()` in [R/gaussian-ordinate.R](../../R/gaussian-ordinate.R) |
| Refers to | [`.configuration_laws()`](dot-configuration_laws.md), [`.mixture_precision()`](dot-mixture_precision.md) |
| Referred to by | [`.configuration_laws()`](dot-configuration_laws.md), [`.mixture_precision()`](dot-mixture_precision.md) |
| Name also occurs in | `.configuration_laws()` |

## Model and estimand of conditional prior parameters

Given a gate state and the scales in one posterior draw, a free
coefficient vector $`\theta`$ with Gaussian prior has mean $`m`$
and precision $`Q`$. Obtain its quadratic penalty
$`(\theta-m)^\top Q(\theta-m)`$ and record the values held fixed.
Do this for the observed state and each proposed side of a gate.

## Derivation

1. Store scalar precision and mean in `precision` and `mean`. Missing
   precision holds a point or unsupported nuisance at `value`. An
   unsupported proposed side rules out that configuration.
2. For untruncated t, Cauchy and Laplace laws, [`.mixture_precision()`](dot-mixture_precision.md)
   draws the current precision given the coefficient. Simulating an
   unused coefficient first gives its scale from the prior since
   $`\int p(L\mid x)p(x)\,dx=p(L)`$. Use these precisions for
   proposed sides outside `single`. Inside it, keep the full atom-free
   scalar law (including any truncation) in `laws` for quadrature
   with temporary zero precision. Untruncated Normal and flat laws
   always keep their own precision.
3. For an exchangeable unit of dimension $`d`$, `.structured_sd()`
   uses global scale $`\tau`$ alone for ridge, or
   $`\tau\sqrt V`$ with $`V\sim\mathrm{Gamma}((d+1)/2,1/2)`$
   for lasso. For horseshoe use $`\tau\lambda`$ with half-Cauchy
   local scale, adding the slab precision if present. Apply the declared
   scale multiplier before taking the inverse variance.
4. A g prior has zero scalar entries and a joint block based on
   $`G=X_c^\top X_c/n`$. Given scale $`\sqrt g`$ and factor $`a`$, `joint`
   supplies $`G/(a^2g)`$. The open subset uses its principal precision
   block. A sampled multiplier in the predictor acts separately.

## What must not change

A point fixes a coordinate. A flat prior leaves it free. Keep the same
scale draw for every configuration using a shared prior.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-ordinate.R` and `tests/testthat/test-jeffreys.R`
