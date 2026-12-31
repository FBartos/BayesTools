<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Spread of repeated Bayes factors

Adds descriptive statistics when converting [`bf.bt_bridge_result()`](bf.bt_bridge_result.md) to a table.

| | |
| --- | --- |
| Function | `as.data.frame.bt_bf_repetitions()` in [R/evidence.R](../../R/evidence.R) |
| Refers to | [`bf.bt_bridge_result()`](bf.bt_bridge_result.md), [`bt_quantiles()`](bt_quantiles.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the range and interquartile range

For paired estimates $`v_r`$ on the requested scale, report the minimum,
maximum and $`Q(0.75)-Q(0.25)`$ across repetitions. A population
uncertainty interpretation of this spread is Not stated.

## Derivation

1. Apply `range` and `IQR` directly to `x$bf` using the default type 7
   quartiles described in [`bt_quantiles()`](bt_quantiles.md). Copy the median-based ratio separately.

## What must not change

The interquartile range is on the reported scale. It does not estimate
the Monte Carlo error from the shared posterior draws.

## Decisions

None recorded

## Checks

* `tests/testthat/test-evidence-api.R`
* `tests/testthat/test-maths-evidence.R`
