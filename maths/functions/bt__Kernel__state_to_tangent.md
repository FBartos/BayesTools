<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Tangent coordinates for adapting a block

Record scalar and simplex variation for [`Kernel::fit_pca()`](bt__Kernel__fit_pca.md).

| | |
| --- | --- |
| Function | `bt::Kernel::state_to_tangent()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::Kernel::fit_pca()`](bt__Kernel__fit_pca.md), [`bt::Kernel::tangent_dir_to_step()`](bt__Kernel__tangent_dir_to_step.md) |
| Referred to by | [`bt::Kernel::fit_pca()`](bt__Kernel__fit_pca.md), [`bt::Kernel::tangent_dir_to_step()`](bt__Kernel__tangent_dir_to_step.md) |
| Name also occurs in | `src/samplers.cpp` |

## Model and estimand of the continuous block coordinates

At fixed indicators each Dirichlet vector has unit sum. Estimate its
covariance in the subspace orthogonal to the all-ones vector.

## Derivation

**Step 1.** Copy each continuous scalar and omit discrete entries.

**Step 2.** For a simplex of length $`m`$, `sum_prev` accumulates the first
$`k`$ coordinates for $`k=1,\ldots,m-1`$. Store

```math
u_k=(\sum_{j=1}^k x_j-k x_{k+1})/\sqrt{k(k+1)}.
```

These rows have norm one and sum zero. Each later row is constant
on the support of an earlier row, so their inner product vanishes.

## What must not change

Use the same entry order in [`Kernel::tangent_dir_to_step()`](bt__Kernel__tangent_dir_to_step.md). The
discarded coordinate is constant only on the simplex.

## Decisions

None recorded

## Checks

* `tests/testthat/test-phase-ab-contracts.R`
* `RoBMA/tests/testthat/test-sampler-ownership.R`
* `maths/checks/sampler-maps.py`
