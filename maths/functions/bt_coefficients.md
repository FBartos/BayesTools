<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reported coefficients of a design

Gives the linear map, names and axes of fixed and random coefficients for
tables, draws and tests in every package.

| | |
| --- | --- |
| Function | `bt_coefficients()` in [R/coefficient-coding.R](../../R/coefficient-coding.R) |
| Refers to | [`bt_term_cells()`](bt_term_cells.md) |
| Referred to by | none |
| Name also occurs in | `bt_random_coefficients()` |

## Model and estimand of reported coefficients

For coefficients $`\beta`$ of `design` return $`L`$ such that
$`L\beta`$ holds the reported quantities. With `"effects"` a row is the
contribution of a term at one combination of factor levels, per unit of its
numeric predictors. It is the deviation of a level from the average for
centered contrasts and its difference from the reference level for treatment
contrasts. With `"raw"` the rows are the coefficients themselves, except that
an ordered term has the total and the shares that its prior declares.

## Derivation

1. `"effects"` stacks the blocks of [`bt_term_cells()`](bt_term_cells.md) without reference rows.
   Columns of other terms are zero.
2. `"raw"` is the identity. A treatment or independent column is the
   indicator of one level, so its coefficient belongs to that level.
   Columns of other codings have no level and are numbered.
3. Rows multiply `basis`, so that they apply to the fitted coefficients.
4. An ordered unit has increments $`\beta_j=T s_j`$ with
   $`\sum_j s_j=1`$ in `units`. The row of ones gives the total
   $`\sum_j\beta_j=T`$. The sampled shares $`s_j`$ are listed in `shares`
   with their monitors, because they are ratios of coefficients. A basis that
   only multiplies a unit by a constant keeps its shares. A change of the origin
   adds other coefficients to the increments. They are then neither
   $`T s_j`$ nor shares of a total, and the unit reports its columns.

## What must not change

Multiply the draws of all coefficients jointly. A change of the origin moves
coefficients between terms.

## Decisions

`2027-01-01-two-modes-of-factor-summaries`

## Checks

`tests/testthat/test-coefficient-coding.R`
