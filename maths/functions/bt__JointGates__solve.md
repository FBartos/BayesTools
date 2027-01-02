<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Normal proposal conditional on a gate mask

Returns the mean or a draw of the active regression coefficients.

| | |
| --- | --- |
| Function | `bt::JointGates::solve()` in [src/joint_gates.h](../../src/joint_gates.h) |
| Refers to | [`bt::JointGates::condition()`](bt__JointGates__condition.md) |
| Referred to by | [`bt::JointGates::propose()`](bt__JointGates__propose.md) |
| Name also occurs in | `.ordered_eval_component()`, `.r2_basis()`, `.r2_contrast()`, `.r_shift()`, `src/bt_bridge_core.h`, `src/budget_sweep.h`, `src/gaussian-average.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/joint_gates.h`, `src/mode-jumps.cpp`, `src/nested_intercepts.h`, `src/normal_sweep.h`, `src/polya_gamma.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the active proposal

For the factor `fit.lower` and right hand side `fit.mode` from
[`JointGates::condition()`](bt__JointGates__condition.md), the active normal has precision $`LL^\top`$
and mean $`L^{-\top}m`$.

## Derivation

1. With `rng` add independent unit normal noise to `m`. Without it
   use `m` directly to obtain the deterministic anchor.
2. Solve the transposed system. The transformed noise has covariance
   $`L^{-\top}L^{-1}`$. Fill the inactive positions with zeros.

## What must not change

The predictor uses zeros in closed columns. The raw inactive nodes receive separate prior draws.

## Decisions

None recorded

## Checks

`tests/testthat/test-joint-gates.R`.
