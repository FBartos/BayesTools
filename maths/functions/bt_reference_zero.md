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
Indeed, $`P\sum_{j>1}\beta_j1[g=j]`$ vanishes at level one.
The function checks for the lower term by deleting the factor from the
axis set. R coding handles these omissions by promotion.

## What must not change

The restriction concerns a term coefficient. Other terms can contribute
to the predictor at the same level.

## Decisions

None recorded

## Checks

`tests/testthat/test-design.R`.
