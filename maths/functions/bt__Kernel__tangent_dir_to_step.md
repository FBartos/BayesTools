<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Lift a direction to a simplex

Map a column of the frozen basis to a step for [`Kernel::line()`](bt__Kernel__line.md).

| | |
| --- | --- |
| Function | `bt::Kernel::tangent_dir_to_step()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::Kernel::line()`](bt__Kernel__line.md), [`bt::Kernel::state_to_tangent()`](bt__Kernel__state_to_tangent.md) |
| Referred to by | [`bt::Kernel::state_to_tangent()`](bt__Kernel__state_to_tangent.md) |
| Name also occurs in | `src/samplers.cpp` |

## Model and estimand of the block direction

For the row-orthonormal map $`U`$ in [`Kernel::state_to_tangent()`](bt__Kernel__state_to_tangent.md),
a displacement $`w v`$ in tangent coordinates needs the unique
zero-sum simplex step $`d=U^\top wv`$.

## Derivation

1. For each column entry add `coef` to the first $`k`$ positions and
   subtract $`k`$ times that value at position $`k+1`$.
2. Set the last displacement to minus the preceding sum. Since
   $`UU^\top=I`$, this recovers the chosen displacement on the plane.

## What must not change

The fixed step scale affects bracketing only. Never renormalize a
proposed position after a line move.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-contracts.R`
* `RoBMA/tests/testthat/test-sampler-ownership.R`
* `maths/checks/sampler-maps.py`
