<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Parameters of each observation

Gathers parameters for [`bt_row_loglik()`](bt_row_loglik.md) and the JAGS likelihood.

| | |
| --- | --- |
| Function | `bt::rows::Data::gather()` in [src/row_families.h](../../src/row_families.h) |
| Refers to | [`bt_row_loglik()`](bt_row_loglik.md) |
| Referred to by | [`bt::rows::Conditional::sum()`](bt__rows__Conditional__sum.md), [`bt::rows::Density::logDensity()`](bt__rows__Density__logDensity.md), [`bt_rows()`](bt_rows.md) |
| Name also occurs in | `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_families.h`, `src/row_nodes.h`, `src/row_updates.h` |

## Model and estimand of the Gaussian scale with an average

Let $`y_i\sim N(\mu_i,\sigma_i^2/w_i)`$ conditionally, with
$`w_i`$ from `size`. For `average` $`A>0`$, preserve the log
scale differences $`x_i-x_j`$ while enforcing

```math
\sum_i w_i\sigma_i^2=A^2\sum_i w_i.
```

For other parameters simply recover the supplied predictor or scalar.

## Derivation

**Step 1.** Write $`\log\sigma_i=x_i+c`$. Substitution gives `shift`

```math
c=\log A-\tfrac12\log\left[\sum_i w_i e^{2x_i}/\sum_i w_i\right].
```

**Step 2.** `scalar[0]` holds $`\log A`$. `log_average` subtracts
`top` $`=\max x_i`$ inside the exponent and adds it back after
halving the logarithm. `out` then holds the actual log scales.

## What must not change

Average the unadjusted squared scales with weights before dividing
by the observation weights to get the sampling variances.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-maths-likelihood-kernels.R`
