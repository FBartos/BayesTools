<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Precision of individual bridge estimates

Collects the per-repetition diagnostics of [`.bridge_solve()`](dot-bridge_solve.md).

| | |
| --- | --- |
| Function | `bt_bridge_error_measures()` in [R/evidence.R](../../R/evidence.R) |
| Refers to | [`.bridge_solve()`](dot-bridge_solve.md) |
| Referred to by | none |
| Name also occurs in | `error_measures.bt_bridge_result()` |

## Model and estimand of relative squared error

For evidence $`Z`$ and estimate $`\widehat Z`$, the relative mean
squared error is $`E[(\widehat Z/Z-1)^2]`$ under repeated sampling
with a fixed proposal law.

## Derivation

1. Ignoring squared relative bias gives $`\mathrm{Var}(\widehat Z)/Z^2`$.
   Estimate it by `re2` $`=\mathrm{cv}^2`$ using the first-order
   log error. Retain the percentage, log error and overlap unchanged.

## What must not change

No pooling across repetitions. Warp-III has no reported relative measures.

## Decisions

None recorded

## Checks

* `tests/testthat/test-maths-evidence.R`
* `tests/testthat/test-bridge-native.R`
