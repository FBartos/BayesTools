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

For residual unit $`s`$, loadings $`L`$ and independent standard
Normal group innovations $`b`$, write $`\eta=o+X\beta+sZLb`$.
Gaussian observations have $`Y_i\mid\eta_i\sim N(\eta_i,\sigma_i^2/w_i)`$.
For latent models use the joint kernel of observations and augmentation.
Supply the scales, weights and linear terms needed to integrate $`b`$
and evaluate the likelihood as a quadratic in $`\beta`$.

## Derivation

**Step 1.** In units of $`s`$ the precision is $`v_i=w_i(s/\sigma_i)^2`$.
Expanding the residual square gives `given` with rows for
$`v_i`$ and $`v_i y_i`$. The reduction handles the stored
offset. For ordinary Gaussian data $`\sigma_i=s`$. An additional
offset $`d`$ without group effects subtracts
$`X^\top\mathrm{diag}(w)d`$ (`shift`) from the linear score.

**Step 2.** For latent models, `RowLaw::draw` samples the augmentation given
the current predictor, with the approximations of [`bt_latent_gaussian()`](bt_latent_gaussian.md).
The joint log kernel in $`\eta`$ is

```math
\sum_i(k_i\eta_i-v_i\eta_i^2/2)/s^2.
```

Completing the square gives pseudo-response $`k_i/v_i`$ for
$`v_i>0`$. Reuse the same terms for all gates. Here $`s=1`$
except for Student t.

## What must not change

A row SD precedes precision weighting. Loadings are in units of `sd`.

## Decisions

None recorded

## Checks

`tests/testthat/test-rows.R` and `tests/testthat/test-gaussian-ordinate.R`
