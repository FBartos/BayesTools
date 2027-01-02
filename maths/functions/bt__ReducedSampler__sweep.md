<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Forward and backward Gaussian sweeps

| | |
| --- | --- |
| Function | `bt::ReducedSampler::sweep()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::latent_update()`](bt__ReducedSampler__latent_update.md), [`bt::budget::refresh_closed()`](bt__budget__refresh_closed.md), [`bt::budget::rescale()`](bt__budget__rescale.md), [`bt::budget::update_fixed()`](bt__budget__update_fixed.md) |
| Referred to by | [`bt::ReducedSampler::latent_update()`](bt__ReducedSampler__latent_update.md) |
| Name also occurs in | `.bridge_score_piece()`, `.bridge_standardize()`, `.bridge_unwhiten()`, `.bridge_whiten()`, `.budget_share_density()`, `.check_r_matrix()`, `.design_build()`, `.design_codes()`, `.design_matrix()`, `.dilution_weight()`, `.effect_block()`, `.ordered_eval_component()`, `.ordinate_integrate()`, `.r2_balanced_moment()`, `.r2_basis()`, `.r2_moment()`, `.removed_density()`, `.removed_residual()`, `.shared_gram()`, `.smooth_columns()`, `.structured_limits()`, `bt_basis()`, `bt_gate_dilution()`, `bt_gate_draws()`, `bt_gate_probability()`, `bt_rows()`, `post_prob.bt_bridge_result()`, `src/budget-sweep.cpp`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian_joint.h`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of forward and backward Gaussian sweeps

Condition on a reduced Gaussian quadratic and all undeclared nodes. Preserve the
joint prior times this likelihood in standardized coefficients and relative
variances.

## Derivation

1. Update fixed directions and gates with [`update_fixed()`](bt__budget__update_fixed.md), refresh unused halves,
   redistribute closed amounts with [`refresh_closed()`](bt__budget__refresh_closed.md) and apply [`budget::rescale()`](bt__budget__rescale.md)
   when eligible.
2. Update the conditionally normal block, direct coefficients and any residual
   scale. Move the correlations and variances when the effects are integrated.
3. A reversed proposal has no residual SD step. Reverse both the order of the blocks
   and the order inside each block, taking the adjoint of the composition. Equal
   mixing with its adjoint gives the working proposal in [`latent_update()`](bt__ReducedSampler__latent_update.md).

## What must not change

The assigned component variance must have just one owner. Reversing the outer order
alone does not reverse a multilevel proposal.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
