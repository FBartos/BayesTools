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

Approximate a quantile of the normalized displayed curve. Interpolation
is Not stated in the help. The implementation spreads each trapezoid's
mass uniformly across its interval.

## Derivation

1. Keep finite pairs with $`y\ge0`$ and sort by $`x`$. Each segment gives
   `area` $`A_i=(x_{i+1}-x_i)(y_i+y_{i+1})/2`$.
2. Divide cumulative areas by `total`. In the first crossing interval
   interpolate the tabulated CDF linearly between `c0` and `c1`,
   giving $`x_i+(x_{i+1}-x_i)(p-c_0)/(c_1-c_0)`$.

## What must not change

Interpolate cumulative area. Integrating a sloping density within
the crossing interval gives a different quantile.

## Decisions

None recorded

## Checks

`tests/testthat/test-plotting-core.R`, `tests/testthat/test-maths-laws-identities.R`
