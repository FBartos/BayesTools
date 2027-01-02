<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Loading factors at the current scale

Decide whether an inverse transformation is available for this block.

| | |
| --- | --- |
| Function | `bt::EffectMoves::loadings()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | [`bt::Loading::set()`](bt__Loading__set.md) |
| Referred to by | none |
| Name also occurs in | `.code_loadings()`, `.concave_rows()`, `.configuration_laws()`, `.effect_basis()`, `.effect_sites()`, `.gaussian_code()`, `.gaussian_values()`, `.likelihood_draws()`, `.rows_code()`, `.sampler_components()`, `.sampler_correlations()`, `.sampler_spreads()`, `bt_averaged_loglik()`, `bt_effect_law()`, `bt_gaussian_effects()`, `bt_gaussian_inclusion()`, `bt_gaussian_loglik()`, `bt_gaussian_ordinate()`, `bt_gaussian_sampler()`, `bt_group_loglik()`, `bt_normal_effects()`, `src/bt_sampler_plan.h`, `src/effect-law.cpp`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/jags-console.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/reduced-sampler.cpp`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of loading factors at the current scale

The contribution of a retained coefficient is a scalar loading `s` times a
covariance factor and an independent normal innovation. At zero loading its
innovation has no effect on the predictor.

## Derivation

1. Read `loading` and any current lower triangular `factor`.
2. For a positive loading use [`Loading::set()`](bt__Loading__set.md) for each group. Otherwise skip
   the inverse move.

## What must not change

Never divide by a closed gate or replace a zero loading by a small positive
one.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R`
