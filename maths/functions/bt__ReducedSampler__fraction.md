<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Primitive budget fractions

| | |
| --- | --- |
| Function | `bt::ReducedSampler::fraction()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt_r2_budget()`](bt_r2_budget.md) |
| Referred to by | [`bt::ReducedSampler::coordinate()`](bt__ReducedSampler__coordinate.md) |
| Name also occurs in | `.budget_plan()`, `.draw_condition()`, `bt_r2_atoms()`, `bt_r2_budget()`, `bt_r2_sds()`, `src/bt_sampler_plan.h`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian_reduced.h`, `src/nested_intercepts.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/samplers.cpp` |

## Model and estimand of primitive budget fractions

An allocation probability and its complement determine the odds or the two sides of
a partition in [`bt_r2_budget()`](bt_r2_budget.md).

## Derivation

1. For an ordinary node return `x` and one minus `x`. For log odds $`t`$, evaluate
   the two inverse logits at $`t`$ and $`-t`$.

## What must not change

The small side must retain its own representation on the logit scale.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
