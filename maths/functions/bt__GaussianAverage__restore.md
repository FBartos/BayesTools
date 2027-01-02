<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reverse draw of group innovations

Completes the partially collapsed update.

| | |
| --- | --- |
| Function | `bt::GaussianAverage::restore()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | [`bt::GaussianClusters::integrate()`](bt__GaussianClusters__integrate.md) |
| Referred to by | none |
| Name also occurs in | `src/bt_allocation_conv.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian_joint.h`, `src/latent_rows.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/samplers.cpp` |

## Model and estimand of the innovation conditional

Given final `beta` and scales, draw all independent-prior Gaussian
innovations conditional on the observations, in reverse elimination order.

## Derivation

1. Subtract the contribution `drawn` of later innovations. Integrate
   earlier ones to obtain rows with residuals $`r_i`$, precisions
   $`w_i`$ and loadings $`u_i`$ for stage `s`.
2. Within each group, [`GaussianClusters::integrate()`](bt__GaussianClusters__integrate.md) gives
   $`h=1+\sum_i w_i u_i^2`$. Draw a normal with mean
   $`\sum_i w_i u_i r_i/h`$ and variance $`1/h`$.
3. Rebuild the original loadings before adding the draw to `drawn`.

## What must not change

A zero loading gives a prior draw. Later stages must use the final variance coordinates.

## Decisions

None recorded

## Checks

RoBMA's `tests/testthat/test-gaussian-average.R` checks the difference between two restored innovations.
