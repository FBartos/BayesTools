<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Exact conditional inclusion

| | |
| --- | --- |
| Function | `bt::ReducedSampler::gate_steps()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::log_prior()`](bt__ReducedSampler__log_prior.md) |
| Referred to by | [`bt::ReducedSampler::adapt_partition()`](bt__ReducedSampler__adapt_partition.md) |
| Name also occurs in | `src/reduced-sampler.cpp`, `src/row_updates.h` |

## Model and estimand of exact conditional inclusion

For each specified binary gate, condition on the other coordinates, with the
supplied likelihood integrating the associated innovations.

## Derivation

1. Write both states in turn. Add [`ReducedSampler::log_prior()`](bt__ReducedSampler__log_prior.md) to the supplied log
   likelihood for every allowed state.
2. Subtract the larger log weight and draw proportionally to the two masses. Store
   the result before evaluating the next gate.

## What must not change

Keep joint prior weights. A zero-mass state cannot win against a finite state.

## Decisions

None recorded

## Checks

`tests/testthat/test-rows.R`, `tests/testthat/test-maths-row-gates.R` and
`tests/testthat/test-variance-components.R`.
