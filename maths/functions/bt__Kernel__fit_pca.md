<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Learning slice directions during adaptation

Choose a basis for [`Kernel::sweep()`](bt__Kernel__sweep.md). This changes proposal widths only.

| | |
| --- | --- |
| Function | `bt::Kernel::fit_pca()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::Kernel::state_to_tangent()`](bt__Kernel__state_to_tangent.md), [`bt::Kernel::sweep()`](bt__Kernel__sweep.md), [`bt::Kernel::update()`](bt__Kernel__update.md) |
| Referred to by | [`bt::Kernel::state_to_tangent()`](bt__Kernel__state_to_tangent.md) |
| Name also occurs in | `src/samplers.cpp` |

## Model and estimand of the adaptation covariance

Estimate the covariance of [`Kernel::state_to_tangent()`](bt__Kernel__state_to_tangent.md) from warm-up
states with every continuous coordinate active. The posterior after
adaptation is conditional on a fixed set of directions.

## Derivation

1. [`Kernel::update()`](bt__Kernel__update.md) accumulates `m2` by adding the outer product of
   deviations from the old and new means. Symmetrize, divide by
   $`n-1`$ and add the common diagonal `ridge` to form `A`.
2. A Jacobi rotation with tangent `t` solves
   $`t^2+2\,\mathrm{tau}\,t-1=0`$ to zero the selected off-diagonal.
   Rotate `V` in the same order. Its columns stay orthonormal even
   if the sweep limit is reached.
3. Use 2.5 times the estimated SD on each axis with the stated width
   bounds. If there are too few observations, retain the previous basis.

## What must not change

Freeze the basis before retained sampling. Width limits must never
restrict the support of a coordinate.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-contracts.R`
* `RoBMA/tests/testthat/test-sampler-ownership.R`
