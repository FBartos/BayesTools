<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional likelihood of size or degrees of freedom

Used in shape updates and by [`bt_shape_ordinate()`](bt_shape_ordinate.md).

| | |
| --- | --- |
| Function | `bt::reduced::ShapeProfile::operator()` in [src/latent_rows.h](../../src/latent_rows.h) |
| Refers to | [`bt::reduced::row_log_likelihood()`](bt__reduced__row_log_likelihood.md), [`bt_shape_ordinate()`](bt_shape_ordinate.md) |
| Referred to by | none |
| Name also occurs in | `.transform_double()`, `bt_affine()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_sampler_runtime.h`, `src/budget_sweep.h`, `src/jags-console.cpp`, `src/latent_rows.h`, `src/nested_intercepts.h`, `src/normal_sweep.h`, `src/row_updates.h` |

## Model and estimand of the shape profile

Condition on all predictors $`\eta_i`$, including effects, and scale
$`s`$. For negative binomial size or Student degrees of freedom
$`a>0`$, return the sum of the marginal row log likelihoods up to
terms independent of $`a`$. Auxiliary variables are integrated out.
The conditional shape density is proportional to the prior times
the exponential of this sum.

## Derivation

**Step 1.** From [`bt::reduced::row_log_likelihood()`](bt__reduced__row_log_likelihood.md), retain the gamma ratios
$`R`$ and expand the negative binomial log odds. `load` stores
$`x_i=e^{\eta_i}`$ for counts and $`x_i=[(y_i-\eta_i)/s]^2`$
for Student rows. The two profiles are

```math
\sum_i[y_i\eta_i-y_i\log a+R(a,y_i)-(a+y_i)\log(1+x_i/a)],
```

```math
\sum_i[R(a/2,1/2)-\tfrac12\log a-\tfrac{a+1}{2}\log(1+x_i/a)].
```

**Step 2.** `constant_` and `total_` store the sums of $`y_i\eta_i`$ and
$`y_i`$ for counts. Group equal counts to reuse gamma ratios.
`logs` sums log factors by taking the log of short products.

**Step 3.** If all $`x_i/a<10^{-4}`$, approximate $`a\log(1+x_i/a)`$
by $`x_i-x_i^2/(2a)+x_i^3/(3a^2)`$. `sum_` and `weighted_`
hold the three power sums without and with weights $`y_i`$.

## What must not change

Shape-dependent normalization survives even when the predictor is fixed.
Prior and coordinate Jacobian belong to the caller.

## Decisions

None recorded

## Checks

* `tests/testthat/test-latent-rows.R`
* `tests/testthat/test-shape-ordinate.R`
