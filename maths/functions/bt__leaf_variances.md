<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Variances along a tree of shares

Convert the total standard deviation and split fractions to component
variances.

| | |
| --- | --- |
| Function | `bt::leaf_variances()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | none |
| Referred to by | [`bt::EffectMoves::read_pair()`](bt__EffectMoves__read_pair.md) |
| Name also occurs in | `src/effect-moves.cpp` |

## Model and estimand of variances along a tree of shares

With nonnegative root `x[0]` and fractions $`h_s`$, the variance of leaf
$`m`$ is the squared root times the product of its path factors.

## Derivation

1. Initialize `v` with the root squared.
2. A positive entry of `paths` multiplies by $`h_s`$, a negative one by
   $`1-h_s`$ and zero leaves the value unchanged. Each split therefore
   preserves its parent variance.

## What must not change

The root is an SD. Keep dormant components in this transformation.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
