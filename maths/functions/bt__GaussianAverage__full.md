<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional likelihood on declared rows

Checks the Gaussian likelihood against the observation graph.

| | |
| --- | --- |
| Function | `bt::GaussianAverage::full()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | [`bt::GaussianAverage::integrate()`](bt__GaussianAverage__integrate.md) |
| Referred to by | none |
| Name also occurs in | `.sampler_normal()`, `.test_partition()`, `.test_piece()`, `.test_ratio()`, `.variance_law()`, `bt_hypothesis()`, `bt_ordinate()`, `inst/include/BayesTools_cpp20.hpp`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gate-dilution.cpp`, `src/gaussian-average.cpp`, `src/gaussian_joint.h`, `src/joint_gates.h`, `src/latent_rows.h`, `src/mode-jumps.cpp`, `src/nested_intercepts.h`, `src/normal_sweep.h`, `src/orbit.h`, `src/reduced-sampler.cpp`, `src/row_families.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the conditional graph score

At state `x`, condition on every innovation. For each declared row
the mean is its gated regression plus the loaded group effects.

## Derivation

1. Use [`GaussianAverage::integrate()`](bt__GaussianAverage__integrate.md) with zero stages to form `P` and `offset`.
2. Subtract the contributions of `U` to obtain `e` and sum
   $`(\log P_i-P_i e_i^2)/2`$. A fixed whitening determinant cancels in differences.

## What must not change

Do not integrate any innovation in the comparison with the graph.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-average.R`.
