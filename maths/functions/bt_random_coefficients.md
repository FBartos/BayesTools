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

The fitted coefficients of a group are $`u\sim N(0,G)`$. The columns of a centered
factor have covariance $`\sigma^2 I`$ for one combination of the other
predictors of its term. The reported coefficients are $`v=Bu`$ with the
`basis` $`B`$, which can have more rows than columns. With `"effects"` report
the SD of the deviation $`w_l^\top v`$ of a level from the average of the
levels, the correlation of each deviation with the other coefficients, and the
multiple correlation of a coefficient with all deviations. With `"raw"` report
the SDs and correlations of the coefficients $`v_j`$.

## Derivation

**Step 1.** `.random_elements()` groups the columns. The rows $`w_l`$ of
[`bt_term_cells()`](bt_term_cells.md) have the same length within a group because the rows of a
centered contrast matrix have one length, and a Kronecker product
multiplies lengths. In the fitted units $`\mathrm{SD}(w_l^\top u)=\sigma\|w_l\|`$
is then the same for all levels. It is $`\sigma`$ for mean differences and
$`\sigma\sqrt{(K-1)/K}`$ for an orthonormal contrast of $`K`$ levels.

**Step 2.** Rows `left` and `right` multiply `basis`, so that they apply to the fitted
coefficients. `bt_random_values()` evaluates
$`\mathrm{Cor}(xu,yu)=xGy^\top/\sqrt{xGx^\top yGy^\top}`$.

**Step 3.** `.covariance_form()` writes $`xGy^\top`$ as a linear form of the free
parameters of $`G`$, the variances of the units and the covariances
between two units of a correlated block. A zero form is a correlation that the
structure sets to zero. Levels with equal forms of their variances have one SD.
Their correlations are then fixed by the contrast at $`-1/(K-1)`$. Both are
left out.
An ordered factor has a row for the sum of its steps up to each level.

**Step 4.** In other units the slope deviations of `f:x` add to those of `f`. With a
correlation between the two, the SDs differ between the levels, and each
level has a row. The correlation of two levels is then estimated and listed.

**Step 5.** The multiple correlation $`R`$ of $`x^\top u`$ with the columns $`Yu`$ of a factor is

```math
R^2=\frac{c^\top V^+c}{x^\top Gx},\quad c=YGx,\quad V=YGY^\top.
```

It does not depend on the contrast. Gaussian elimination of $`V`$ adds the squared
covariance with each new direction over its variance and skips directions
without variance.

## What must not change

The prior of $`\sigma`$ belongs to the contrast columns in both codings. The root
of the sum of squared correlations is the multiple correlation only for
uncorrelated columns.

## Decisions

`2027-01-01-two-modes-of-factor-summaries`,
`2027-01-01-formula-parsing-changes-treatment-factors-only`,
`2026-10-30-centered-factors-are-exchangeable-units`

## Checks

`tests/testthat/test-coefficient-coding.R`
