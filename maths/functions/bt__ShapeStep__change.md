<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Likelihood ratio for a changed shape

| | |
| --- | --- |
| Function | `bt::ShapeStep::change()` in [src/latent_shape.h](../../src/latent_shape.h) |
| Refers to | [`bt::ReducedSampler::dispersion()`](bt__ReducedSampler__dispersion.md), [`bt::ShapeStep::draw()`](bt__ShapeStep__draw.md) |
| Referred to by | [`bt::ReducedSampler::dispersion()`](bt__ReducedSampler__dispersion.md) |
| Name also occurs in | `.budget_share_density()`, `.check_r_matrix()`, `bt_gaussian_ordinate()`, `bt_group_loglik()`, `bt_quantile()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_allocation_conv.h`, `src/bt_bridge_core.h`, `src/bt_covariance_factors.h`, `src/bt_summaries.h`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/effect-law.cpp`, `src/effect-moves.cpp`, `src/gate-dilution.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/jags-target.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/nested_intercepts.h`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_families.h`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of likelihood ratio for a changed shape

Given negative binomial observations and two predictors, evaluate the log likelihood
at the new predictor and shape minus that at the previous predictor and shape, with
the augmentation integrated out.

## Derivation

1. Read the profile at `before` while it still contains the original predictor from
   [`ShapeStep::draw()`](bt__ShapeStep__draw.md).
2. Load the proposed `eta` at unit scale, score `after` and subtract the original
   value.

## What must not change

The order of evaluation matters. Include the shape-dependent normalizers. The
proposal and prior terms belong to [`ReducedSampler::dispersion()`](bt__ReducedSampler__dispersion.md).

## Decisions

None recorded

## Checks

`glmmBMA/tests/testthat/test-component-anchors.R`.
