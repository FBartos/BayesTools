<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Restoring graph coordinates

| | |
| --- | --- |
| Function | `bt::ReducedSampler::encode()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt_r2_budget()`](bt_r2_budget.md) |
| Referred to by | [`bt::ReducedSampler::write()`](bt__ReducedSampler__write.md) |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of restoring graph coordinates

Given a state in log variance and direction coordinates, reconstruct the primitives
of [`bt_r2_budget()`](bt_r2_budget.md) and the normal block, sampling nuisance coordinates from their
conditional priors.

## Derivation

1. Sum the unit amounts to get `W`. Encode the open total when redistributed.
   Reconstruct the sticks from suffix sums or multiply fractions by a fresh
   unit-rate Gamma total of shape `total_shape`, independent of Dirichlet shares.
2. Set each split from `f` and `h`. Conditional on a direction, an isotropic normal
   radius has a chi law independent of the direction. Scale `delta` to a fresh
   normal norm. Closed directions keep fresh prior coordinates.
3. The normal overload reverses scaling and whitening, restores gates and inverts
   the scale powers. For closed columns restore the latent coordinates.

## What must not change

Restore each shared amount once. Do not retain a direction as though it had unit
normal radius.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
