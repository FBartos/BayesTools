<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional Gaussian coefficients on the response scale

Tests use the same mean update as the distributional sampler.

| | |
| --- | --- |
| Function | `bt_row_draws()` in [src/row-families.cpp](../../src/row-families.cpp) |
| Refers to | [`bt::reduced::RowLaw::draw()`](bt__reduced__RowLaw__draw.md), [`bt_rows()`](bt_rows.md) |
| Referred to by | none |
| Name also occurs in | `src/jags-target.cpp`, `src/row-families.cpp` |

## Model and estimand of Gaussian and Student mean updates

Given the other parameters of [`bt_rows()`](bt_rows.md), a Gaussian response has
variance $`\sigma_i^2/d_i`$ for weight $`d_i`$. A Student response
has scale $`\sigma_i`$ and degrees of freedom $`\nu_i`$. At the
current mean $`x_i`$, draw coefficients of the complete log likelihood
$`k_i x-w_i x^2/2`$ in a candidate mean $`x`$.

## Derivation

1. For a Gaussian row expand the squared residual to obtain
   $`w_i=d_i/\sigma_i^2`$ and $`k_i=w_i y_i`$.
2. For Student errors draw the relative precision $`\lambda_i`$
   as in [`bt::reduced::RowLaw::draw()`](bt__reduced__RowLaw__draw.md) with the row's own scale and
   degrees of freedom. `gaussian_rows` divides by the squared scale
   here, so $`w_i=\lambda_i/\sigma_i^2`$ and $`k_i=w_i y_i`$.

## What must not change

The weights already include the scale. Use them with unit residual scale.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-maths-t6.R`
