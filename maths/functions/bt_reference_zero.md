<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reference effects fixed by missing terms

Identifies restrictions imposed by declared treatment coding.

| | |
| --- | --- |
| Function | `bt_reference_zero()` in [R/design.R](../../R/design.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of omitted reference coefficients

If a term multiplies a product $`P`$ by treatment columns of $`g`$
and the term for $`P`$ is absent, its reference coefficient is zero.

## Derivation

The unshifted product $`P\sum_{j>1}\beta_j1[g=j]`$ vanishes at level one.
Delete the factor to check for the lower term. R coding uses promotion.

## What must not change

Column centering can add a constant at the reference level. Check each
predictor separately because joined designs lack the coding field.

## Decisions

None recorded

## Checks

`tests/testthat/test-design.R`.
