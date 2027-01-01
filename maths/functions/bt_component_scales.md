<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Component standard deviations at predictor settings

| | |
| --- | --- |
| Function | `bt_component_scales()` in [R/regression.R](../../R/regression.R) |
| Refers to | [`bt::evaluate_covariance_factors()`](bt__evaluate_covariance_factors.md), [`bt_regression()`](bt_regression.md) |
| Referred to by | [`bt_regression()`](bt_regression.md) |
| Name also occurs in | none |

## Model and estimand of a component SD

For component $`k`$, draw $`r`$ and setting $`i`$, the SD is

```math
\sigma_{kri}=s_{kr}\exp(X_{ki}\gamma_{kr}),
```

where $`X_{ki}`$ excludes the intercept, $`\gamma_{kr}`$ contains
log SD slopes and $`s_{kr}\ge0`$ is the natural baseline SD.
Not stated in the component specification is how to combine separate
axis SDs into one baseline.

## Derivation

1. Without `axis_ids`, use `root$id` for `base`. With separate axes
   the scalar column is still required, but `base` is the RMS of the axis SDs,
   $`s_{kr}=\sqrt{\sum_{a=1}^q s_{kra}^2/q}`$, matching the scale
   factored out by [`evaluate_covariance_factors()`](bt__evaluate_covariance_factors.md).
2. Multiply the slope draws by the transposed slope design to get `eta`.
   Multiply `base` by `exp(eta)`, repeating the baseline unchanged when
   there are no slopes. [`bt_regression()`](bt_regression.md) writes the same expression.

## What must not change

A zero baseline gives zero at every setting. Apply the exponential to
the SD before forming any variance.

## Decisions

None recorded

## Checks

`tests/testthat/test-joint-design.R`
