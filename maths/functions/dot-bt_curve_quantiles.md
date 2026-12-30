<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Approximate quartiles of a displayed curve

Locates the central part of a trace for `bt_resolve_ycap()`.

| | |
| --- | --- |
| Function | `.bt_curve_quantiles()` in [R/plot-axes.R](../../R/plot-axes.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.bt_layer_x_extent()`, `bt_resolve_ycap()` |

## Model and estimand of a quantile from grid ordinates

The target is a quantile of the normalized displayed curve.
The interpolation convention between knots is Not stated.

## Derivation

1. Sort the finite nonnegative ordinates. Each straight segment gives
   `area` $`A_i=(x_{i+1}-x_i)(y_i+y_{i+1})/2`$.
2. Divide cumulative areas by `total`. In the first crossing interval
   interpolate the tabulated CDF linearly between `c0` and `c1`,
   giving $`x_i+(x_{i+1}-x_i)(p-c_0)/(c_1-c_0)`$.

## What must not change

This approximation assumes uniform mass within each interval.
It depends on grid resolution and the displayed domain.

## Decisions

None recorded

## Checks

`tests/testthat/test-plotting-core.R`, `tests/testthat/test-maths-t1.R`
