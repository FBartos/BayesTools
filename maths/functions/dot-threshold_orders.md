<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Normalization of ordered thresholds

[`.rows_code()`](dot-rows_code.md) adds this log factor to the joint score.

| | |
| --- | --- |
| Function | `.threshold_orders()` in [R/rows.R](../../R/rows.R) |
| Refers to | [`.rows_code()`](dot-rows_code.md) |
| Referred to by | [`.rows_code()`](dot-rows_code.md) |
| Name also occurs in | `.rows_code()` |

## Model and estimand of the threshold prior

For $`m=K-1`$ independent draws from a common proper continuous density
$`p`$, condition on $`\tau_1<\cdots<\tau_m`$. The target is the
log multiplier of $`\prod_j p(\tau_j)`$ inside that region.

## Derivation

1. Exchangeability and zero tie probability give each permutation
   probability $`1/m!`$. Its inverse contributes $`\log\Gamma(m+1)`$.
2. Fixed ordered values and models without thresholds have multiplier one.

## What must not change

Count distinct thresholds. The code also adds $`\log(m!)`$ for
identical improper priors, which this factor cannot normalize.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
