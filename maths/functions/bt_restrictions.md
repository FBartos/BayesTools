<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Effects that a formula fixes at zero

`bt_restrictions()` lists them and words the messages of the packages.

| | |
| --- | --- |
| Function | `bt_restrictions()` in [R/design.R](../../R/design.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of restricted effects

Write a term as the product of an axis $`v`$ and the remaining axes, whose
product is the lower-order term $`L`$, the intercept if there are none. If
$`L`$ is not in the formula, its effect is zero at the origin of
$`v`$. This is the average of the levels for a centered contrast, the first level for
treatment and ordered contrasts, and the training mean for a centered
numeric predictor.

## Derivation

1. The columns of $`v`$ vanish at this origin. Their average over the levels
   is zero for centered contrasts, the entries of the first level are zero for
   treatment and cumulative contrasts, and $`(x-\bar x)/s=0`$ at the mean.
2. Independent and cumulative-levels contrasts span the constant. A term
   with such factors in addition to $`L`$ therefore contains $`L`$, and no
   effect is fixed. This is also why R parsing avoids the restriction.
3. A numeric predictor with a mean of zero has its origin at zero
   also without centering, so it is not listed.

## What must not change

The messages inform. They name the alternative and do not ask for a change.

## Decisions

`2027-01-01-formula-parsing-changes-treatment-factors-only`

## Checks

`tests/testthat/test-design.R`.
