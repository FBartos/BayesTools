<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Covariance parameters at fixed effects

Update covariance parameters after integrating unused innovation directions.

| | |
| --- | --- |
| Function | `bt::EffectMoves::covariance()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | [`bt::Loading::set()`](bt__Loading__set.md) |
| Referred to by | [`bt::EffectMoves::update()`](bt__EffectMoves__update.md) |
| Name also occurs in | `.build_working_spec()`, `.effect_block()`, `.effect_plan()`, `bt_random_shares()`, `bt_random_values()`, `prior_random()`, `random_block()`, `inst/include/BayesTools_cpp20.hpp`, `src/api.cpp`, `src/bt_covariance_factors.h`, `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/effect_moves.h`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/jags-console.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/orbit.h`, `src/reduced-sampler.cpp`, `src/samplers.cpp` |

## Model and estimand of covariance parameters at fixed effects

At fixed observed effects `u` in a group, their distribution is normal with
covariance $`CC^\top`$ from [`Loading::set()`](bt__Loading__set.md). The graph likelihood remains
constant.

## Derivation

1. Compute `u` at the old loading. For each trial scalar parameter
   reconstruct all factors.
2. Slice on the prior log density plus the sum of $`-\log|\det C|-\|C^{-1}u\|^2/2`$ over groups.
3. After the last update, start from a unit normal `z` and add the lift of
   $`u-Az`$. This leaves an independent normal projection in the null
   space. A square invertible factor needs no random start.

## What must not change

Use the determinant of the visible factor, and retain the unused uncertainty.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
