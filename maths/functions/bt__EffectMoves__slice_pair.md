<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Three slice directions for two log variances

Alternate separate log variance changes with a change of allocation.

| | |
| --- | --- |
| Function | `bt::EffectMoves::slice_pair()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | none |
| Referred to by | [`bt::EffectMoves::trade()`](bt__EffectMoves__trade.md) |
| Name also occurs in | `src/effect-moves.cpp` |

## Model and estimand of three slice directions for two log variances

The input density is with respect to the two log variances $`x,y`$. For
their total and allocation use $`t=\log(e^x+e^y)`$ and $`d=x-y`$.

## Derivation

1. Slice each log variance holding the other fixed.
2. At fixed `total` change `logit` by a scalar step. Invert with
   $`x=t-\log(1+e^{-d})`$ and $`y=t-\log(1+e^d)`$. The determinant from
   $`(t,d)`$ to $`(x,y)`$ is minus one.
3. Save the new log density after each move for the next slice.

## What must not change

No second allocation Jacobian is needed in log variance coordinates.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
