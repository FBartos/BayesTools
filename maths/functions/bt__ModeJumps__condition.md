<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional approximation for a closed gate

Reuse an unclustered fit after removing ordinary location columns.

| | |
| --- | --- |
| Function | `bt::ModeJumps::condition()` in [src/mode-jumps.cpp](../../src/mode-jumps.cpp) |
| Refers to | none |
| Referred to by | [`bt::ModeJumps::build()`](bt__ModeJumps__build.md) |
| Name also occurs in | `bt_gate_sum()`, `selection_model()`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/joint_gates.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of conditional approximation for a closed gate

Partition the fitted normal into kept coordinates $`K`$ and closed
coordinates $`C`$. The proposal starts from the law of the former given
$`u_C=0`$.

## Derivation

1. Recover precision $`Q=LL^\top`$. In the normal quadratic, fixing the
   closed coordinates at zero gives precision $`Q_{KK}`$ and mean
   $`m_K+Q_{KK}^{-1}Q_{KC}m_C`$.
2. Solve for this `shift` and evaluate the actual reduced cell at the
   resulting mean. Divide its density by the conditional normal height.

## What must not change

The positive shift comes from subtracting the closed mean. Clustered cells
get separate fits.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R` and `maths/checks/jump-identities.py`
