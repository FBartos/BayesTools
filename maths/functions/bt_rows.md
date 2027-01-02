<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Predictors and data of a distributional mixed model

Prepares the row laws for [`bt_regression()`](bt_regression.md) and [`bt_row_loglik()`](bt_row_loglik.md).

| | |
| --- | --- |
| Function | `bt_rows()` in [R/rows.R](../../R/rows.R) |
| Refers to | [`bt::rows::Data::gather()`](bt__rows__Data__gather.md), [`bt::rows::log_density()`](bt__rows__log_density.md), [`bt_regression()`](bt_regression.md), [`bt_row_loglik()`](bt_row_loglik.md) |
| Referred to by | [`.rows_code()`](dot-rows_code.md), [`bt::ReducedSampler::predictor_update()`](bt__ReducedSampler__predictor_update.md), [`bt::reduced::linear_predictor()`](bt__reduced__linear_predictor.md), [`bt::rows::Conditional::sum()`](bt__rows__Conditional__sum.md), [`bt::rows::Predict::evaluate()`](bt__rows__Predict__evaluate.md), [`bt::rows::log_density()`](bt__rows__log_density.md), [`bt_gaussian_sampler()`](bt_gaussian_sampler.md), [`bt_regression()`](bt_regression.md), [`bt_row_draws()`](bt_row_draws.md), [`bt_row_loglik()`](bt_row_loglik.md) |
| Name also occurs in | `.likelihood_draws()`, `.rows_check()`, `src/deleted_rows.h`, `src/latent_rows.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_families.h`, `src/row_nodes.h`, `src/row_updates.h` |

## Model and estimand of the predictors of a row

Given coefficients, scalar parameters and group innovations, observations
are independent with the laws in [`bt::rows::log_density()`](bt__rows__log_density.md). For parameter
$`j`$ and observation $`i`$, the predictor is

```math
\eta_{ij}=o_{ij}+X_{ij}\beta_j+u_j\sum_b Z_{ijb}L_{jb}z_{jb,g_b(i)},\qquad z_{jbg}\sim N(0,I).
```

Innovations are independent across terms, groups and predictors.
With `members` replace $`z_{jb,g_b(i)}`$ by
$`\sum_g M_{ibg}z_{jbg}`$ using the supplied weights unchanged.
The unit $`u_j`$ is one except for Gaussian `mu` with `average`
$`A`$, when it is $`A`$. Then $`\sum_i w_i\sigma_i^2=A^2\sum_i w_i`$
for `size` weights $`w_i`$ and sampling variance $`\sigma_i^2/w_i`$.

## Derivation

1. `.join_designs()` stacks the designs on a block diagonal. In each
   block `offset` gives $`o`$, `random` gives the rows of $`Z`$
   and their group indices. The family used to store each design
   selects a reduction plan. The response law comes from `family`.
2. `.row_response()` stores log response as `size` for gamma and inverse
   Gaussian, and both log proportions for beta. These are cached terms
   in densities on the original response scale. `constant` contains
   the data terms derived in [`bt::rows::log_density()`](bt__rows__log_density.md).
3. Positive `source` indexes a predictor. A negative value indexes a
   scalar by its absolute value. Thresholds retain their values. All
   other scalars enter the native calculation as logarithms.
4. Under `average`, [`bt::rows::Data::gather()`](bt__rows__Data__gather.md) removes any common
   shift from the log scales. Subtracting column means from `X` and
   the mean from `offset` changes only that shift.

## What must not change

Keep `mu` first. It specifies a location, mean, proportion or base
count mean according to the family. Preserve all group memberships.
Gaussian `size` multiplies precision. It does not replicate observations.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-maths-likelihood-kernels.R`
