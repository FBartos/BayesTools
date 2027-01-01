<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional variance of an excluded component

Refresh dormant variance leaves conditional on the active ones.

| | |
| --- | --- |
| Function | `bt::EffectMoves::redraw()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | [`bt::tree_position()`](bt__tree_position.md) |
| Referred to by | [`bt::EffectMoves::update()`](bt__EffectMoves__update.md) |
| Name also occurs in | `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/orbit.h` |

## Model and estimand of conditional variance of an excluded component

When a gate is closed the data do not depend on that leaf at fixed remaining
variances. Its conditional density follows from the entire tree prior.

## Derivation

1. Multiply the old variance by $`\exp(t)`$ and recover the original
   coordinates with [`tree_position()`](bt__tree_position.md).
2. Add the prior log densities and the log derivative `step` up to a fixed
   constant. Slice in $`t`$ and install the resulting root and shares
   before the next leaf.

## What must not change

Changing a dormant leaf must preserve every active variance.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
