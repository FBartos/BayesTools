<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Marginal approximation beside prior draws

Remove the half-line coordinates from one normal proposal by integration.

| | |
| --- | --- |
| Function | `bt::ModeJumps::set_others()` in [src/mode-jumps.cpp](../../src/mode-jumps.cpp) |
| Refers to | [`bt::ModeJumps::proposal()`](bt__ModeJumps__proposal.md) |
| Referred to by | [`bt::ModeJumps::proposal()`](bt__ModeJumps__proposal.md) |
| Name also occurs in | `src/mode-jumps.cpp` |

## Model and estimand of marginal approximation beside prior draws

Given the cell fit with precision $`Q`$, `others` has the subvector mean
and covariance $`(Q^{-1})_{RR}`$ on `rest`.

## Derivation

1. Solve against selected coordinate vectors to obtain the required columns
   of $`Q^{-1}`$.
2. Restrict to `rest`, factor this covariance and solve once more for its
   precision. Use the resulting normal in [`ModeJumps::proposal()`](bt__ModeJumps__proposal.md).

## What must not change

Restrict the covariance before inverting it. Restricting the precision would
condition on the omitted values.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R` and
`tests/testthat/test-clustered-jumps.R` and `maths/checks/jump-identities.py`
