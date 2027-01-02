<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Minimum length change of an innovation

Change the observed random coefficients by a specified amount.

| | |
| --- | --- |
| Function | `bt::Loading::lift()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | none |
| Referred to by | [`bt::EffectMoves::translate()`](bt__EffectMoves__translate.md) |
| Name also occurs in | `src/effect-moves.cpp` |

## Model and estimand of minimum length change of an innovation

For full row rank `A` and desired change `v`, find the increment of least
squared norm with $`A\Delta z=v`$.

## Derivation

1. A minimizing vector is perpendicular to the null space, hence $`\Delta z=A^\top h`$.
2. Solve $`CC^\top h=v`$ using `Loading::whiten()` and back substitution,
   then add $`A^\top h`$ to `z`.

## What must not change

Leave the orthogonal complement unchanged. With a fresh normal start this is
the conditional draw given the observed coefficients.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
