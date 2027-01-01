<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint branch and gate update

Enumerate the two gate states for every branch in [`Kernel::sweep()`](bt__Kernel__sweep.md).

| | |
| --- | --- |
| Function | `bt::Kernel::joint_branch_gate()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::Kernel::fit_working_chart()`](bt__Kernel__fit_working_chart.md), [`bt::Kernel::sweep()`](bt__Kernel__sweep.md) |
| Referred to by | [`bt::Kernel::fit_working_chart()`](bt__Kernel__fit_working_chart.md), [`bt::Kernel::sweep()`](bt__Kernel__sweep.md) |
| Name also occurs in | `src/samplers.cpp` |

## Model and estimand of the joint finite conditional

Let $`b`$ be the branch and $`g`$ a binary gate. Condition on other
nodes, a common slab coordinate `u` and centered innovations
`gamma_tilde`. The probability of each cell is its full or surrogate
graph density at the reconstructed state times the map determinant.

## Derivation

**Step 1.** Probe each branch with the gate closed. Remove cluster contributions
from the offset. Use [`Kernel::fit_working_chart()`](bt__Kernel__fit_working_chart.md) for each distinct
offset. On a domain failure use the same prior map for both gate states.

**Step 2.** Invert the current slab map. For each cluster define `cluster_shift`
using the pre-integration response and precision,

```math
a_{bg}=\frac{l^\top P(y-o_b-gX\beta_{bg})}{1+l^\top P l}.
```

Subtract this from the current innovation, or use zero shift where
the map has no cluster terms.

**Step 3.** Reconstruct each `cell_x` using that cell's slab map and innovation
$`\tilde\gamma+a_{bg}`$. Its triangular derivative leaves only
`log_jac` of an open working map. Add this to the conditional log
score, keeping the original state unchanged for the current cell.

**Step 4.** Sample the normalized `lp`. The reverse enumeration has the same
offsets and common coordinates, so the two transition flows equal
the product of the two cell masses divided by their sum over all cells.

## What must not change

Keep branch-specific offsets, inactive slab priors and all cells.
Innovation centering must use the same rows as the working design.

## Decisions

None recorded

## Checks

* `tests/testthat/test-cpp20-abi-codec.R`
* `tests/testthat/test-maths-gaussian-joint.R`
* `maths/checks/sampler-maps.py`
