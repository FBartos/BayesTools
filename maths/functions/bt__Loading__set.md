<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Observed part of a random coefficient vector

Build a factor for the coefficients visible in one group.

| | |
| --- | --- |
| Function | `bt::Loading::set()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | none |
| Referred to by | [`bt::EffectMoves::covariance()`](bt__EffectMoves__covariance.md), [`bt::EffectMoves::loadings()`](bt__EffectMoves__loadings.md) |
| Name also occurs in | `.conditional_priors()`, `.decompose_pairs()`, `.design_combinations()`, `.design_joint()`, `bt_grid()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_allocation_conv.h`, `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-moves.cpp`, `src/gate-dilution.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/jags-console.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_families.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of observed part of a random coefficient vector

For a unit normal vector $`z`$ let $`u=Az`$, where `A` selects the
observed rows of the scaled coefficient factor $`sL`$. Then $`u\sim N(0,AA^\top)`$ before any fixed group transform.

## Derivation

1. Select the rows `observed` and build `C` by factoring
   $`AA^\top=CC^\top`$. Accumulate the log diagonal product in `log_det`.
2. `Loading::apply()` computes $`Az`$. `Loading::whiten()` solves for
   $`C^{-1}u`$, a unit normal in the observed subspace.

## What must not change

Factor only visible coefficients. Refuse this move when a pivot is unusable,
leaving the ordinary update available.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
