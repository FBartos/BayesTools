<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Initial state of a Gaussian sweep

| | |
| --- | --- |
| Function | `bt::ReducedSampler::read()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::decode()`](bt__ReducedSampler__decode.md), [`bt_gaussian_sampler()`](bt_gaussian_sampler.md) |
| Referred to by | [`bt::ReducedSampler::write()`](bt__ReducedSampler__write.md) |
| Name also occurs in | `bt_structured_draws()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_sampler_plan.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian_reduced.h`, `src/joint_gates.h`, `src/mode-jumps.cpp`, `src/orbit.h`, `src/reduced-sampler.cpp`, `src/row_families.h`, `src/samplers.cpp` |

## Model and estimand of initial state of a Gaussian sweep

Condition on graph coordinates, their gates and the residual SD. Reconstruct the
coefficients in units of `sd` and the relative covariance factors for
[`bt_gaussian_sampler()`](bt_gaussian_sampler.md).

## Derivation

1. Read gates before [`ReducedSampler::decode()`](bt__ReducedSampler__decode.md). Normalize an open directional
   coordinate to length $`\sqrt f`$ and apply its unit map. Read other
   coefficients from their primitives or the physical graph values.
2. For nested intercepts reconstruct the shares from successive sticks and validate
   the resulting loading of every level. For a closed slope temporarily open its
   gate to recover the full row including its correlation, then restore the graph.
3. Keep the group SDs in relative units and correlation coordinates in their
   declared parametrization.

## What must not change

The declared state must reproduce the graph. A zero row alone cannot determine a
closed slope direction.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
