<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian conditional predictor

| | |
| --- | --- |
| Function | `bt::ReducedSampler::gaussian_update()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | [`bt::ReducedSampler::predictor_update()`](bt__ReducedSampler__predictor_update.md), [`bt::reduced::weigh()`](bt__reduced__weigh.md), [`bt_row_draws()`](bt_row_draws.md) |
| Name also occurs in | `src/latent_rows.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_updates.h` |

## Model and estimand of Gaussian conditional predictor

Given the other predictors, update a conditionally Gaussian predictor with its group
innovations marginalized, then restore the innovations.

## Derivation

1. Draw any augmentation in `gaussian_rows`. For averaged scale multiply both `k`
   and `w` by the squared SD because the reduced density divides the quadratic by
   that quantity.
2. Sweep the reduced posterior. If the SD changes, translate the reference log scale
   by the difference in log SDs.
3. For each gate evaluate both integrated likelihoods. Draw innovations using the
   final coefficients and loading matrix and recompute the predictor.

## What must not change

Do not condition gate probabilities on stale innovations.

## Decisions

None recorded

## Checks

`tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
