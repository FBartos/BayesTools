<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Random term gate proposals

| | |
| --- | --- |
| Function | `bt::ReducedSampler::gate_proposals()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `src/reduced-sampler.cpp`, `src/row_updates.h` |

## Model and estimand of random term gate proposals

For a binary gate, update the gate and innovations of terms whose factors change,
conditional on the remaining terms and coefficients.

## Derivation

1. A deterministic flip is its own reverse. Evaluate the prior score of each graph
   and build each predictor excluding every changing term.
2. For each changed term evaluate the old innovation in the reverse proposal or
   generate the new one. Add the normal log prior less the proposal log density
   returned by `propose`.
3. Add the actual row log likelihood. The difference of the two scores is the log
   Metropolis ratio. Accept the new gate, innovations and predictor together or
   restore them all.

## What must not change

Both directions must use the same set of affected terms. Do not include an affected
term in its own proposal offset.

## Decisions

None recorded

## Checks

`tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
