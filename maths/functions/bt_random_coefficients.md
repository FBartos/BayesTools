<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reported SDs and correlations of random coefficients

Lists the contrasts whose covariances the packages report, test and plot.

| | |
| --- | --- |
| Function | `bt_random_coefficients()` in [R/coefficient-coding.R](../../R/coefficient-coding.R) |
| Refers to | [`bt_term_cells()`](bt_term_cells.md) |
| Referred to by | [`bt_random_law()`](bt_random_law.md) |
| Name also occurs in | none |

## Model and estimand of reported random coefficients

The coefficients of a group are $`u\sim N(0,G)`$. The columns of a centered
factor have covariance $`\sigma^2 I`$ for one combination of the other
predictors of its term. With `"effects"` report the SD of the deviation
$`w_l^\top u`$ of a level from the average of the levels, the correlation of
each deviation with the other coefficients, and the multiple correlation of a
coefficient with all deviations. With `"raw"` report the SDs and correlations of
the coefficients $`u_j`$.

## Derivation

1. `.random_elements()` groups the columns. The rows $`w_l`$ of
   [`bt_term_cells()`](bt_term_cells.md) have the same length within a group because the rows of a
   centered contrast matrix have one length, and a Kronecker product
   multiplies lengths. Hence $`\mathrm{SD}(w_l^\top u)=\sigma\|w_l\|`$ is the
   same for all levels. It is $`\sigma`$ for mean differences and
   $`\sigma\sqrt{(K-1)/K}`$ for an orthonormal contrast of $`K`$ levels.
2. Rows `left` and `right` multiply `basis`, so that they apply to the fitted
   coefficients. `bt_random_values()` evaluates
   $`\mathrm{Cor}(xu,yu)=xGy^\top/\sqrt{xGx^\top yGy^\top}`$.
3. The multiple correlation is $`\sqrt{\sum_k r_k^2}`$, with $`r_k`$ the
   correlations with the uncorrelated columns of the factor. This is the
   square root of the explained variance and does not depend on the contrast.
4. Correlations within a centered factor are fixed by the contrast,
   $`-1/(K-1)`$ for two of $`K`$ levels. They are not listed, and neither
   are correlations that the structure sets to zero.
5. A change of the origin adds the coefficients of other terms to a level. In
   `.same_variance()` the levels keep one SD if their weights have equal
   lengths in every group of columns with a common SD and no covariances
   between these groups enter. Otherwise the SD and the multiple correlation are
   in `omitted`.

## What must not change

The prior of $`\sigma`$ belongs to the contrast columns in both codings.

## Decisions

`2027-01-01-two-modes-of-factor-summaries`,
`2026-10-30-centered-factors-are-exchangeable-units`

## Checks

`tests/testthat/test-coefficient-coding.R`
