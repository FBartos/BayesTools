<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional observation weights and offsets

Prepares the data for the Gaussian reduction in [`.configuration_laws()`](dot-configuration_laws.md).

| | |
| --- | --- |
| Function | `.likelihood_draws()` in [R/gaussian-ordinate.R](../../R/gaussian-ordinate.R) |
| Refers to | [`.configuration_laws()`](dot-configuration_laws.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md) |
| Referred to by | [`.configuration_laws()`](dot-configuration_laws.md) |
| Name also occurs in | `.configuration_laws()` |

## Model and estimand of observation precision

Given residual unit $`s`$, loadings $`L`$ and independent standard
Normal group innovations $`b`$, let

```math
Y_i\mid b,\beta\sim N(o_i+X_i\beta+sZ_iLb,\sigma_i^2/w_i).
```

Supply the scales, weights and linear terms needed to integrate $`b`$
and evaluate the likelihood as a quadratic in $`\beta`$.

## Derivation

1. In units of $`s`$ the precision is $`v_i=w_i(s/\sigma_i)^2`$.
   Expanding the residual square gives `given` with rows for
   $`v_i`$ and $`v_i y_i`$. The reduction handles the stored
   offset. For ordinary Gaussian data $`\sigma_i=s`$. An additional
   offset $`d`$ without group effects subtracts
   $`X^\top\mathrm{diag}(w)d`$ (`shift`) from the linear score.
2. For latent likelihoods supply `effects` and `shape` to draw
   conditional quadratic terms given the current predictor. The unit
   is one except for Student t. The same latent draw serves all gate
   states. The approximations of [`bt_latent_gaussian()`](bt_latent_gaussian.md) carry through.

## What must not change

A row SD precedes precision weighting. Loadings are in units of `sd`.

## Decisions

None recorded

## Checks

`tests/testthat/test-rows.R` and `tests/testthat/test-gaussian-ordinate.R`
