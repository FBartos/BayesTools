<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Inclusion implied by a zero spike

Converts an explicit zero component into a gate for domain compilers.

| | |
| --- | --- |
| Function | `bt_spike_gate()` in [R/mixture.R](../../R/mixture.R) |
| Refers to | [`bt_mixture()`](bt_mixture.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the probability of selecting a non-spike component

In [`bt_mixture()`](bt_mixture.md) let $`A`$ contain the indices other than declared
points at zero. With both classes present use $`I=1[J\in A]`$.

## Derivation

1. Summing component masses gives $`P(I=1)=\sum_{j\in A}w_j/\sum_jw_j`$.
   Conditional on inclusion `active` assigns probability
   $`w_j/\sum_{i\in A}w_i`$ to each retained law.

## What must not change

Pool all zero spikes. Keep nonzero points and the multiplier.
Without both classes return the input unchanged.

## Decisions

None recorded

## Checks

`tests/testthat/test-structured-laws.R`, `tests/testthat/test-maths-laws.R`
