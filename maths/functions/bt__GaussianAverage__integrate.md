<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Marginal rows after eliminating group effects

Supplies the regression or the scale likelihood.

| | |
| --- | --- |
| Function | `bt::GaussianAverage::integrate()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | [`bt::GaussianClusters::integrate()`](bt__GaussianClusters__integrate.md) |
| Referred to by | [`bt::GaussianAverage::cells()`](bt__GaussianAverage__cells.md), [`bt::GaussianAverage::full()`](bt__GaussianAverage__full.md), [`bt::GaussianAverage::loading()`](bt__GaussianAverage__loading.md), [`bt::GaussianAverage::scales()`](bt__GaussianAverage__scales.md) |
| Name also occurs in | `.convolve_pair()`, `bt_gate_mean()`, `selection_model()`, `src/bt_allocation_conv.h`, `src/bt_bridge_core.h`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/group_quadrature.h`, `src/joint_gates.h`, `src/latent_rows.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row_families.h`, `src/samplers.cpp` |

## Model and estimand of the partially integrated data

Given `x` and variance mask `on`, observations have mean
$`X\beta+\sum_s U_s z_s`$, independent unit normal group innovations
and diagonal residual precision `P`. Integrate the first `last` innovation
columns. An omitted `beta` leaves the regression columns free.

## Derivation

1. Form `U` as the declared random design times `loading()` or the
   sampled intercept SD. Add the enabled residual variance `b` times
   `mult` to the sampling variance. Already whitened rows have unit precision.
2. Subtract the fixed predictor and `extra` through `offset`.
3. At each stage [`GaussianClusters::integrate()`](bt__GaussianClusters__integrate.md) removes one innovation
   by a unit triangular transformation. Apply that same map to every
   later column of `U`. The transformed precisions include the determinant.

## What must not change

Eliminate inner groups first. Each transformed row must retain one owner in every remaining term.

## Decisions

None recorded

## Checks

`maths/checks/gaussian-average.py` and RoBMA's `tests/testthat/test-gaussian-average.R`.
