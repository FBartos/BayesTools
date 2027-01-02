<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Coordinates of a split

| | |
| --- | --- |
| Function | `bt::ReducedSampler::coordinate()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::fraction()`](bt__ReducedSampler__fraction.md) |
| Referred to by | none |
| Name also occurs in | `src/bt_bridge_core.h`, `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/jags-console.cpp`, `src/jags-target.cpp`, `src/latent_rows.h`, `src/latent_shape.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of coordinates of a split

Given two positive amounts `part` and `rest`, encode the first share in the graph
convention of [`ReducedSampler::fraction()`](bt__ReducedSampler__fraction.md).

## Derivation

1. Divide by their sum for a direct node. Taking log odds cancels the sum and gives
   the difference of the two logarithms.

## What must not change

Use the declared representation at `at`.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
