<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Sampling a Gaussian branch and mask

Uses the conditional probabilities from [`GaussianAverage::choose()`](bt__GaussianAverage__choose.md).

| | |
| --- | --- |
| Function | `bt::GaussianAverage::draw()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | [`bt::GaussianAverage::choose()`](bt__GaussianAverage__choose.md) |
| Referred to by | [`bt::GaussianAverage::choose()`](bt__GaussianAverage__choose.md) |
| Name also occurs in | `.further_peaks()`, `.lattice_average()`, `.lattice_shift()`, `.line_average()`, `.line_peaks()`, `.line_sums()`, `bt_averaged_loglik()`, `bt_effect_loglik()`, `bt_normal_effects()`, `src/bt_covariance_factors.h`, `src/bt_summaries.h`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-law.cpp`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the discrete draw

Given log masses `out` and their log normalizer `logsum`, choose
one joint index with probability proportional to its mass.

## Derivation

1. Subtract normalized probabilities from a uniform variate until
   it crosses zero. The last cell receives the remaining interval.

## What must not change

Draw the branch and both sets of gates from the same cell.

## Decisions

None recorded

## Checks

RoBMA's `tests/testthat/test-gaussian-average.R` checks the branch and inclusion probabilities.
