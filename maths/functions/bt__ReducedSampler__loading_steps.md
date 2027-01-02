<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Two conditionings for the loadings

| | |
| --- | --- |
| Function | `bt::ReducedSampler::loading_steps()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `src/reduced-sampler.cpp`, `src/row_updates.h` |

## Model and estimand of two conditionings for the loadings

At fixed coefficients, covariance parameters determine the transformation from
standard innovations to group effects. Update their posterior in two coordinate
systems.

## Derivation

1. At fixed `z` the normal prior is constant. Evaluate `target.sum` at each changed
   loading.
2. At fixed effects the row likelihood is constant. Solve for `next_z` and evaluate
   the effect density with its change of volume via `effects->log_prior`. Skip that
   conditioning if the factor cannot preserve the effects.
3. For each conditioning update correlations and scales, committing the predictor or
   innovations as required.

## What must not change

Only use the centered density where the effect map is supported.

## Decisions

None recorded

## Checks

`tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
