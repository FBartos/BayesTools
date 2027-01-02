<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Selection labels for the location move

Composes the existing transition with [`JointGates::propose()`](bt__JointGates__propose.md).

| | |
| --- | --- |
| Function | `bt::JointGates::update()` in [src/joint_gates.h](../../src/joint_gates.h) |
| Refers to | [`bt::JointGates::propose()`](bt__JointGates__propose.md) |
| Referred to by | none |
| Name also occurs in | `bt_gaussian_ordinate()`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_average.h`, `src/gaussian_joint.h`, `src/jags-console.cpp`, `src/jags-target.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the conditional gate transition

For each declared selection label the conditional target holds
that label and its selection weights fixed while updating location
coefficients, switches and the sampled intercepts.

## Derivation

1. Run `first_` and read the resulting branch.
2. For a declared label read its weights and the current precisions.
   Apply the conditional Metropolis step. Other labels get the identity step.

## What must not change

Use the label after the preceding update. The conditional proposal must leave its own inputs fixed.

## Decisions

None recorded

## Checks

`tests/testthat/test-joint-gates.R` and RoBMA's `tests/testthat/test-joint-gates.R`.
