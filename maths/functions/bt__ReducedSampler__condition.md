<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Working Gaussian reduction

| | |
| --- | --- |
| Function | `bt::ReducedSampler::condition()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::reduced::reduce()`](bt__reduced__reduce.md), [`bt::reduced::weigh()`](bt__reduced__weigh.md) |
| Referred to by | none |
| Name also occurs in | `bt_gate_sum()`, `selection_model()`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/joint_gates.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of working Gaussian reduction

Given weights `w`, linear terms `k` and relative loadings, the working kernel is
$`\exp(k^\top\eta-\sum_i w_i\eta_i^2/2)`$ at unit scale.

## Derivation

1. [`weigh()`](bt__reduced__weigh.md) collects row products. [`reduce()`](bt__reduced__reduce.md) integrates the normal group
   innovations. Bind the resulting precision and score and express them in the
   current residual units.

## What must not change

Supply the offset appropriate to the effects being held fixed.

## Decisions

None recorded

## Checks

`tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
