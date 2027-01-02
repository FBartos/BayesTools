<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior of two log variances

Condition the tree law on all other leaf variances.

| | |
| --- | --- |
| Function | `bt::EffectMoves::pair_prior()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | [`bt::tree_position()`](bt__tree_position.md) |
| Referred to by | [`bt::EffectMoves::exchange()`](bt__EffectMoves__exchange.md), [`bt::EffectMoves::transfer()`](bt__EffectMoves__transfer.md) |
| Name also occurs in | `src/effect-moves.cpp` |

## Model and estimand of prior of two log variances

For coordinates `logs` $`u_1,u_2`$ and unchanged other leaves, the prior in
these coordinates is the root and share density times the inverse tree
Jacobian and $`\exp(u_1+u_2)`$.

## Derivation

1. Install both exponentials in `state.v`. Obtain `state.y` and the log
   Jacobian with [`tree_position()`](bt__tree_position.md).
2. Add both log variances and all affected original prior terms.

## What must not change

Changing one leaf can change several ancestor shares. Include them all.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
