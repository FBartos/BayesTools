<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Training basis for a regression predictor

Freezes the axes used in prediction and the coefficient map [`bt_basis()`](bt_basis.md).

| | |
| --- | --- |
| Function | `bt_design()` in [R/design.R](../../R/design.R) |
| Refers to | [`.design_codes()`](dot-design_codes.md), [`.design_matrix()`](dot-design_matrix.md), [`.design_moments()`](dot-design_moments.md), [`.r_coding()`](dot-r_coding.md), [`.smooth_basis()`](dot-smooth_basis.md), [`bt_basis()`](bt_basis.md) |
| Referred to by | [`.design_codes()`](dot-design_codes.md), [`.design_matrix()`](dot-design_matrix.md), [`.design_moments()`](dot-design_moments.md), [`.r_coding()`](dot-r_coding.md), [`.transform_bind()`](dot-transform_bind.md), [`bt_design_rounding()`](bt_design_rounding.md), [`bt_explained_variance()`](bt_explained_variance.md), [`bt_term_cells()`](bt_term_cells.md), [`bt_total_budget()`](bt_total_budget.md) |
| Name also occurs in | `.design_build()`, `.design_check()`, `.join_designs()` |

## Model and estimand of the fitted design

For a fixed training sample and coefficient vector $`b`$, the model uses
the linear predictor $`Xb`$ with one column for each product specified by
the formula. Its basis depends on the predictors alone. The outcome law
and coefficient priors belong to the calling model.

## Derivation

**Step 1.** `.design_build()` binds transformed calls on original data and records
the levels and numeric columns. Scaled fixed logical axes in R mode use
zero and one unless requested as factors. Random logical axes use the
selected contrast in declared mode and the TRUE indicator in R mode.

**Step 2.** [`.design_codes()`](dot-design_codes.md) or [`.r_coding()`](dot-r_coding.md) supplies the categorical columns.
`.design_layout()` enumerates products with the first axis varying
fastest. The empty product is the intercept.

**Step 3.** Given means and SDs from [`.design_moments()`](dot-design_moments.md), use
$`c=\bar x`$ when centering axes (zero otherwise), and $`s`$
equal to the sample SD when scaling (one otherwise). A transformed
mean within $`10^{-14}n\max_i|x_i|`$ of zero for $`n`$ rows is
treated as zero. The penalized columns of [`.smooth_basis()`](dot-smooth_basis.md) keep divisor one.

**Step 4.** [`.design_matrix()`](dot-design_matrix.md) forms products $`P_{ij}`$. With `center = "columns"`
use zero axis centers and `.design_shift()` to set

```math
X_{ij}=P_{ij}-q_j,\qquad q_j=\frac{\sum_i w_i P_{ij}}{\sum_i w_i}.
```

Set $`q_j=0`$ for the intercept and products involving `linear()` or
`smooth()`. Other centering modes use zero column shifts throughout.

## What must not change

Centering a product differs from multiplying centered axes. Keep all
training choices fixed when evaluating new rows.

## Decisions

None recorded

## Checks

`tests/testthat/test-design.R`, `tests/testthat/test-design-R.R` and
`tests/testthat/test-maths-factor-maps.R`.
