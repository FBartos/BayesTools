<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional shape draw

| | |
| --- | --- |
| Function | `bt::ShapeStep::draw()` in [src/latent_shape.h](../../src/latent_shape.h) |
| Refers to | [`bt::budget::slice()`](bt__budget__slice.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md) |
| Referred to by | [`bt::ReducedSampler::latent_update()`](bt__ReducedSampler__latent_update.md), [`bt::ShapeStep::change()`](bt__ShapeStep__change.md) |
| Name also occurs in | `.further_peaks()`, `.lattice_average()`, `.lattice_shift()`, `.line_average()`, `.line_peaks()`, `.line_sums()`, `bt_averaged_loglik()`, `bt_effect_loglik()`, `bt_normal_effects()`, `src/bt_covariance_factors.h`, `src/bt_summaries.h`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-law.cpp`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of conditional shape draw

For negative binomial or Student rows, hold `eta` and residual scale `sd` fixed.
Target the posterior of the primitive graph node $`x`$ that determines the shape
$`a(x)`$, with density $`p_X(x)\prod_i f(y_i\mid\eta_i,s,a(x))`$ under
[`bt_latent_gaussian()`](bt_latent_gaussian.md).

## Derivation

1. Load the observed row likelihood in `likelihood_`. The dependency path computes
   the shape from the node, including a reciprocal when required.
2. If support is nonnegative, set $`x=e^t`$ and add `at` $`=t`$ to the node log
   prior for the Jacobian. Otherwise slice directly in $`x`$. Reject trials
   outside the support or with invalid shape.
3. Use [`budget::slice()`](bt__budget__slice.md) at fixed width and retain both coordinate and shape.
   Restore the graph until the caller writes the complete update. Adapt the width
   only during adaptation.

## What must not change

The primitive node already carries its own prior. Do not apply a second change of
measure for the deterministic shape. Refresh latent rows after the draw.

## Decisions

None recorded

## Checks

`tests/testthat/test-latent-sampler.R` and `tests/testthat/test-latent-rows.R`.
