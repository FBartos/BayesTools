<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Training basis for a regression predictor

Freezes the axes used in prediction and the coefficient map [`bt_basis()`](bt_basis.md).

| | |
| --- | --- |
| Function | `bt_design()` in [R/design.R](../../R/design.R) |
| Refers to | [`.design_codes()`](dot-design_codes.md), [`.design_matrix()`](dot-design_matrix.md), [`.design_moments()`](dot-design_moments.md), [`.r_coding()`](dot-r_coding.md), [`.smooth_basis()`](dot-smooth_basis.md), [`bt_basis()`](bt_basis.md) |
| Referred to by | [`.design_codes()`](dot-design_codes.md), [`.design_matrix()`](dot-design_matrix.md), [`.design_moments()`](dot-design_moments.md), [`.r_coding()`](dot-r_coding.md), [`.transform_bind()`](dot-transform_bind.md), [`bt_explained_variance()`](bt_explained_variance.md), [`bt_factor_contrasts()`](bt_factor_contrasts.md), [`bt_term_cells()`](bt_term_cells.md), [`bt_total_budget()`](bt_total_budget.md) |
| Name also occurs in | `.complete_designs()`, `.design_check()`, `.join_designs()`, `bt_added_terms()`, `bt_original_designs()`, `bt_random_coefficients()` |

## Model and estimand of the fitted design

For a fixed training sample and coefficient vector $`b`$, the model uses
the linear predictor $`Xb`$ with one column for each product specified by
the formula. Its basis depends on the predictors alone. The outcome law
and coefficient priors belong to the calling model.

## Derivation

**Step 1.** Bind transformed calls on original data and record the levels and numeric
columns. A logical predictor is a factor with the levels FALSE and TRUE.

**Step 2.** [`.design_codes()`](dot-design_codes.md) or [`.r_coding()`](dot-r_coding.md) supplies the categorical columns.
`.design_layout()` enumerates products with the first axis varying
fastest. The empty product is the intercept.

**Step 3.** Given means and SDs from [`.design_moments()`](dot-design_moments.md), use for each numeric axis
$`c=\bar x`$ when centering it (zero otherwise), and $`s`$
equal to the sample SD when scaling it (one otherwise). A transformed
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
training choices fixed when evaluating new rows. The contrast belongs to the
factor and holds in every term. Scaling and parsing are independent options.

## Decisions

`2027-01-01-formula-parsing-changes-treatment-factors-only`

## Checks

`tests/testthat/test-design.R`, `tests/testthat/test-design-R.R` and
`tests/testthat/test-maths-factor-maps.R`.
