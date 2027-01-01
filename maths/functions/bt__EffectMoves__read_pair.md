<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Paired component state

Read the two latent blocks in the coordinates used by joint moves.

| | |
| --- | --- |
| Function | `bt::EffectMoves::read_pair()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | [`bt::leaf_variances()`](bt__leaf_variances.md) |
| Referred to by | none |
| Name also occurs in | `src/effect-moves.cpp` |

## Model and estimand of paired component state

For side $`j`$, leaf variance $`v_j`$ and indicator $`g_j`$, the
loading must be $`g_j\sqrt{v_j}`$. A side without a gate is always
included.

## Derivation

1. Recover both variances with [`leaf_variances()`](bt__leaf_variances.md) and locate the two
   innovation vectors and optional gates.
2. Leave a pair with both loadings zero unchanged. Otherwise compare the
   declared loadings with the gated SDs.

## What must not change

Do not infer the gate from a small variance. A mismatch invalidates the move.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
