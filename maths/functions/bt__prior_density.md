<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Scalar prior factor in an effect move

Evaluate the part of a prior that changes along the proposed direction.

| | |
| --- | --- |
| Function | `bt::prior_density()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.format_tests()`, `.test_piece()`, `.test_ratio()`, `src/effect-moves.cpp` |

## Model and estimand of scalar prior factor in an effect move

Given its fixed parents, a continuous node contributes the log of its JAGS
prior at `value`, up to a constant independent of the change.

## Derivation

1. Read the support and distribution parameters for this chain.
2. Outside the open interval return negative infinity. Inside, evaluate
   `PDF_PRIOR` with the declared bounds.

## What must not change

Only drop terms constant in the move. A prior depending on another moving
parameter needs a joint evaluation.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
