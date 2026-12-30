<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Initial values of stochastic prior nodes

Translates physical starts for `bt_fit()`.

| | |
| --- | --- |
| Function | `bt_initial()` in [R/laws.R](../../R/laws.R) |
| Refers to | [`.correlation_law()`](dot-correlation_law.md), [`bt_law_jags()`](bt_law_jags.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of a start on the sampling scale

For a deterministic map $`X=g(Z)`$ and supplied physical start
$`x`$, initialize the independent stochastic source at $`g^{-1}(x)`$.

## Derivation

1. Select the requested gated `branch` if present. Invert a correlation
   first using [`.correlation_law()`](dot-correlation_law.md). A Beta logit node starts at
   $`\log[x/(1-x)]`$.
2. Solve the assignments in [`bt_law_jags()`](bt_law_jags.md). `value` is $`1/x`$
   for inverse gamma, $`1/x^2`$ for inverse chi and $`xb/(sa)`$
   for beta prime. A direct node keeps $`x`$.

## What must not change

Use strict interior values. Selecting a branch initializes its source
only. A deterministic start has no density Jacobian.

## Decisions

None recorded

## Checks

`tests/testthat/test-backend-portability.R`, `tests/testthat/test-reliability-fixes.R`
