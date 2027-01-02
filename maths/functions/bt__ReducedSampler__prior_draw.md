<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Inactive log scale

| | |
| --- | --- |
| Function | `bt::ReducedSampler::prior_draw()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of inactive log scale

At a closed gate with unchanged likelihood, a separate scale has its conditional
graph prior.

## Derivation

1. Sample the node given its parents, return `power` times its log and restore the
   original graph until the complete state is written.

## What must not change

Budget allocations have a different conditional prior.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
