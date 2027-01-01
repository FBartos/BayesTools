<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint density and replay of a row model

[`bt_regression()`](bt_regression.md) uses these statements for fitting and likelihood replay.

| | |
| --- | --- |
| Function | `.rows_code()` in [R/rows.R](../../R/rows.R) |
| Refers to | [`.threshold_orders()`](dot-threshold_orders.md), [`bt::reduced::linear_predictor()`](bt__reduced__linear_predictor.md), [`bt_regression()`](bt_regression.md), [`bt_row_loglik()`](bt_row_loglik.md), [`bt_rows()`](bt_rows.md) |
| Referred to by | [`.threshold_orders()`](dot-threshold_orders.md), [`bt::reduced::linear_predictor()`](bt__reduced__linear_predictor.md), [`bt::rows::Conditional::gaussian_rows()`](bt__rows__Conditional__gaussian_rows.md), [`bt::rows::Density::logDensity()`](bt__rows__Density__logDensity.md), [`bt::rows::Effects::center()`](bt__rows__Effects__center.md), [`bt::rows::Effects::log_prior()`](bt__rows__Effects__log_prior.md), [`bt::rows::Effects::propose()`](bt__rows__Effects__propose.md), [`bt::rows::Normals::logDensity()`](bt__rows__Normals__logDensity.md), [`bt::rows::Predict::evaluate()`](bt__rows__Predict__evaluate.md), [`bt_regression()`](bt_regression.md) |
| Name also occurs in | `bt_regression()` |

## Model and estimand of the row model given the effects

For the predictors in [`bt_rows()`](bt_rows.md), write $`z`$ for all independent
standard normal innovations and $`\theta`$ for all other parameters.
The joint factor given $`\theta`$ is

```math
\varphi(z)\,C(\theta)\prod_i f_i(y_i\mid\eta_i(z),\theta).
```

Here $`C`$ is the threshold factor from [`.threshold_orders()`](dot-threshold_orders.md).
The row laws enforce the order. Replay conditions on $`z`$
and omits its density.

## Derivation

1. `dbtnormals` generates `btEffect` in group-fastest order with log
   density $`-(z^\top z+\dim(z)\log(2\pi))/2`$. Replay assigns the
   corresponding `auxiliary` values. Both call `btpredict` to compute
   `btEta` by [`bt::reduced::linear_predictor()`](bt__reduced__linear_predictor.md).
2. `last` stores log scalars except thresholds. This evaluates a
   likelihood at given parameter values, so no change of prior measure
   or Jacobian arises. `dbtrows` uses `btZero` as a placeholder and
   sums the log densities plus the constants in `btData`.
3. `first` locates the first row constant in a local copy. Adding
   $`\log C`$ there includes it once in the whole model. The data
   passed to [`bt_row_loglik()`](bt_row_loglik.md) keep the original row constants.

## What must not change

Count the innovation density once. Keep the threshold factor in
both graphs and out of pointwise scores.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
