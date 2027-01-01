<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Scalar log evidence across repetitions

Reduces one model's estimates for [`bf.bt_bridge_result()`](bf.bt_bridge_result.md).

| | |
| --- | --- |
| Function | `logml.bt_bridge_result()` in [R/evidence.R](../../R/evidence.R) |
| Refers to | [`bf.bt_bridge_result()`](bf.bt_bridge_result.md) |
| Referred to by | [`bf.bt_bridge_result()`](bf.bt_bridge_result.md) |
| Name also occurs in | `.onLoad()` |

## Model and estimand of repeated log evidence

With marginal likelihood $`Z=\int p(y\mid x)\pi(x)\,dx`$, each
proposal set yields one estimate $`b_r`$ of $`\log Z`$ using the
same held-out posterior. The scalar estimate is their median.

## Derivation

1. `.log_values()` checks all repetitions. Sort their logs and take the
   middle value or the arithmetic mean of the two middle logs.

## What must not change

Do not discard failed repetitions. The repeated estimates share posterior draws.

## Decisions

None recorded

## Checks

* `tests/testthat/test-evidence-api.R`
* `tests/testthat/test-maths-evidence.R`
