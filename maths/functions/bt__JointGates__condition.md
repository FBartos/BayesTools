<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Probability of a location mask in the proposal

Integrates the normal proposal on the active columns.

| | |
| --- | --- |
| Function | `bt::JointGates::condition()` in [src/joint_gates.h](../../src/joint_gates.h) |
| Refers to | none |
| Referred to by | [`bt::JointGates::propose()`](bt__JointGates__propose.md), [`bt::JointGates::solve()`](bt__JointGates__solve.md) |
| Name also occurs in | `bt_gate_sum()`, `selection_model()`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/joint_gates.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the proposal mask

At fixed shifted innovations and selection inputs, `Q` and `h`
define the quadratic $`h^\top b-b^\top Qb/2`$ in active coefficients.
Their prior precision is diagonal $`D`$. All switch patterns have equal prior mass.

## Derivation

**Step 1.** Select the active submatrix for `mask`. Factor
$`LL^\top=Q_A+D_A`$ into `fit.lower` and solve
$`Lm=h_A`$ into `fit.mode`.

**Step 2.** Completing the square and integrating over the active coefficients
gives `cell.mass` relative to the empty mask,

```math
\tfrac12(\|m\|^2+\log|D_A|)-\sum_j\log L_{jj}.
```

**Step 3.** Inactive normal densities integrate to one.

## What must not change

The determinant includes the slab precision even when the proposal is far from the target.

## Decisions

None recorded

## Checks

`tests/testthat/test-joint-gates.R` and `maths/checks/joint-gates.py`.
