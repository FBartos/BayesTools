<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional Gaussian sampler

| | |
| --- | --- |
| Function | `bt::ReducedSampler::update()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::predictor_update()`](bt__ReducedSampler__predictor_update.md), [`bt_gaussian_sampler()`](bt_gaussian_sampler.md) |
| Referred to by | [`bt_gaussian_sampler()`](bt_gaussian_sampler.md) |
| Name also occurs in | `bt_gaussian_ordinate()`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_average.h`, `src/gaussian_joint.h`, `src/jags-console.cpp`, `src/jags-target.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of conditional Gaussian sampler

Given all nodes outside the declared group, preserve the posterior of
[`bt_gaussian_sampler()`](bt_gaussian_sampler.md). The graph contains physical coefficients or their
determining coordinates and may also contain an augmentation.

## Derivation

1. Delegate separate predictors to [`predictor_update()`](bt__ReducedSampler__predictor_update.md). Otherwise read the current
   graph and bind its integrated quadratic. Apply the fixed adaptation schedule when
   relevant.
2. Run the requested number of Gaussian sweeps or augmented updates. Store the new
   row weights, linear terms and shape with the parameters.
3. Write all coordinates together or restore the original state when the new graph
   cannot be encoded.

## What must not change

Read the latent rows in the same order used to build the plan. The likelihood of the
first sweep already contains the current row weights.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
