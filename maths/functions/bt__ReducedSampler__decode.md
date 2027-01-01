<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reading an allocated variance

| | |
| --- | --- |
| Function | `bt::ReducedSampler::decode()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::budget::log_parts()`](bt__budget__log_parts.md), [`bt::normal::Sweep::run()`](bt__normal__Sweep__run.md), [`bt_r2_budget()`](bt_r2_budget.md) |
| Referred to by | [`bt::ReducedSampler::read()`](bt__ReducedSampler__read.md) |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of reading an allocated variance

Given primitive coordinates and gates in [`bt_r2_budget()`](bt_r2_budget.md), recover the positive
fixed and random amounts whose joint log density is [`log_parts()`](bt__budget__log_parts.md). The other
overload reads the normal coordinates for [`normal::Sweep::run()`](bt__normal__Sweep__run.md).

## Derivation

1. Break successive sticks or divide Gamma amounts by their sum to get `part`. The
   explained odds are `W`. Under redistribution normalize by the share of open units
   when any are open.
2. Multiply `W` by each share and split by `halves`. With redistribution and only
   one open half divide the unit by the fraction of that half first, so that the
   open amount is the entire unit.
3. For the normal block combine base widths with active scale factors, whiten
   correlated coordinates, zero closed columns and store standardized coefficients
   `e` and latent coordinates.

## What must not change

A closed amount can remain positive. Return failure if the graph can no longer
represent an amount.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
