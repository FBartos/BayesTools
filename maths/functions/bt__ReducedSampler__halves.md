<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Fixed and random halves

| | |
| --- | --- |
| Function | `bt::ReducedSampler::halves()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `src/bt_allocation_conv.h`, `src/budget_sweep.h`, `src/reduced-sampler.cpp` |

## Model and estimand of fixed and random halves

A unit has a fixed amount, a random amount or both, conditional on its declared
split.

## Derivation

1. For two halves read the share and its complement. Otherwise give the whole unit
   to its sole half.

## What must not change

A closed gate and an absent half have different priors.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
