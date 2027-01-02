<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Random coefficient loadings

Builds the factor consumed by [`GaussianAverage::integrate()`](bt__GaussianAverage__integrate.md).

| | |
| --- | --- |
| Function | `bt::GaussianAverage::loading()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | [`bt::GaussianAverage::integrate()`](bt__GaussianAverage__integrate.md) |
| Referred to by | none |
| Name also occurs in | `.build_working_spec()`, `.effect_block()`, `.location_rows()`, `bt_deleted_loglik()`, `bt_sampler_program()`, `src/bt_sampler_plan.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/jags-console.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/mode-jumps.cpp`, `src/nested_intercepts.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the Gaussian mixture loadings

Given the switches and total SD `t`, factor the enabled covariance as
$`LL^\top`$. Equal SDs use correlation one half. A free pair has
variances $`2t^2s,2t^2(1-s)`$ and correlation `rho`.

## Derivation

1. For a pair of SDs $`a,b`$, the rows of the lower factor are
   $`(a,0)`$ and $`(b\rho,b\sqrt{1-\rho^2})`$.
2. For three equal SDs the last row, divided by `t`, is
   $`(1/2,1/\sqrt{12},\sqrt{2/3})`$ by taking its two inner products
   with the preceding rows and setting its length to one.
3. For nested pairs use one such two-row factor per level with SDs
   scaled by the square roots of complementary shares.

## What must not change

Store the lower triangles by column. A closed gate removes its variance without redistributing it.

## Decisions

None recorded

## Checks

`maths/checks/gaussian-average.py` and RoBMA's `tests/testthat/test-gaussian-average.R`.
