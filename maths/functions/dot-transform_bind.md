<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Predictor calls conditional on the training data

`.transform_design()` binds the call for `.transform_values()` before
[`bt_design()`](bt_design.md) applies outer centering and scaling.

| | |
| --- | --- |
| Function | `.transform_bind()` in [R/design-transforms.R](../../R/design-transforms.R) |
| Refers to | [`.smooth_basis()`](dot-smooth_basis.md), [`bt_design()`](bt_design.md) |
| Referred to by | none |
| Name also occurs in | `.transform_design()` |

## Model and estimand of transformed predictors

For training data $`D`$ and call $`f`$ the predictor at a row $`x`$
is $`f(x;\theta_D)`$, where $`\theta_D`$ contains all quantities
learned from other rows. It must have the same coordinates whether
evaluated alone or with any other prediction rows.

## Derivation

1. `visit` replaces constants and summaries by their training values.
   For example a centered square becomes $`(x-\bar x_D)^2`$.
   Remaining pointwise operations combine row values with fixed arguments.
2. For `scale()` store $`(x-c_D)/s_D`$ using the training attributes.
   The defaults are the mean and sample SD. Without centering the default
   divisor is $`\sqrt{\sum_i x_i^2/\max(1,n-1)}`$. Omitted operations
   contribute zero center or unit divisor. Factor calls keep fitted levels.
3. Before outer scaling, a single predictor's orthogonal polynomials of
   degrees one through $`k`$ are orthonormal under the unweighted training
   sum and orthogonal to the constant. `coefs` stores the recurrence.
   For several predictors, `polym()` forms products of the marginal bases
   up to total degree $`k`$. These need not be jointly orthogonal.
   Raw polynomials use powers and their products.
   For `ns()` and `bs()` store interior and boundary knots and the basis
   options. Penalized terms use [`.smooth_basis()`](dot-smooth_basis.md).
4. `.transform_restore()` restores input types and levels. Evaluating
   `bound` gives a row per input in the saved coordinate order. Each
   numeric output column then follows the outer design rule.

## What must not change

Compute calls on original inputs. Design frequencies do not refit
polynomial or regression spline knots or enter ordinary summary calls.
They can affect the separate smooth projection and outer standardization.

## Decisions

None recorded

## Checks

`tests/testthat/test-design-transforms.R` and `tests/testthat/test-design-smooths.R`.
