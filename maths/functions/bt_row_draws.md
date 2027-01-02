<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional Gaussian coefficients on the response scale

Tests use the same conditional coefficients as the distributional sampler.

| | |
| --- | --- |
| Function | `bt_row_draws()` in [src/row-families.cpp](../../src/row-families.cpp) |
| Refers to | [`bt::ReducedSampler::gaussian_update()`](bt__ReducedSampler__gaussian_update.md), [`bt::reduced::RowLaw::draw()`](bt__reduced__RowLaw__draw.md), [`bt::reduced::weigh()`](bt__reduced__weigh.md), [`bt_rows()`](bt_rows.md) |
| Referred to by | [`bt::rows::Conditional::gaussian_rows()`](bt__rows__Conditional__gaussian_rows.md) |
| Name also occurs in | `src/jags-target.cpp`, `src/row-families.cpp`, `src/row_updates.h` |

## Model and estimand of Gaussian and Student location updates

Given the other parameters of [`bt_rows()`](bt_rows.md), a Gaussian response has
variance $`\sigma_i^2/d_i`$ for weight $`d_i`$. A Student response
has scale $`\sigma_i`$ and degrees of freedom $`\nu_i`$. At the
current location $`x_i`$, obtain the coefficients of the log
kernel $`k_i x-w_i x^2/2`$ in a candidate location $`x`$.

## Derivation

1. For a Gaussian row expand the squared residual to obtain
   $`w_i=d_i/\sigma_i^2`$ and $`k_i=w_i y_i`$.
2. For Student errors draw the relative precision $`\lambda_i`$
   as in [`bt::reduced::RowLaw::draw()`](bt__reduced__RowLaw__draw.md) with the row's own scale and
   degrees of freedom. `gaussian_rows` divides by the squared scale
   here, so $`w_i=\lambda_i/\sigma_i^2`$ and $`k_i=w_i y_i`$.

## What must not change

Return response-scale coefficients here. The sampler uses unit scale
except for the Gaussian mean with `average` $`A`$. Then
[`gaussian_update()`](bt__ReducedSampler__gaussian_update.md) passes $`A^2 w_i,A^2 k_i`$ as relative coefficients
to [`weigh()`](bt__reduced__weigh.md). The Student layout retains the squared-response term
and $`-n\log A`$ when evaluating the plan at scale $`A`$.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-maths-likelihood-kernels.R`
