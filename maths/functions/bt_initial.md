<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Initial values of stochastic prior nodes

Translates physical starts for [`bt_fit()`](bt_fit.md).

| | |
| --- | --- |
| Function | `bt_initial()` in [R/laws.R](../../R/laws.R) |
| Refers to | [`bt_fit()`](bt_fit.md), [`bt_law_jags()`](bt_law_jags.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of a start on the sampling scale

For a deterministic map $`X=g(Z)`$ and supplied physical start
$`x`$, initialize the independent stochastic source at $`g^{-1}(x)`$.

## Derivation

1. Exclude aliases and structured IDs. A gated `branch` needs a recorded
   Beta logit or exactly one registered direct site. Undo any correlation
   map first. A direct node keeps $`x`$, a Beta logit takes $`\log[x/(1-x)]`$.
2. For ungated sources invert the assignments in [`bt_law_jags()`](bt_law_jags.md).
   Use $`1/x`$ for inverse gamma, $`1/x^2`$ for inverse chi and
   $`xb/(sa)`$ for beta prime with shapes $`a,b`$ and scale $`s`$.
   Points, mixtures and signed radii have no independent scalar start here.

## What must not change

Use strict interior values. Selecting a branch initializes its source
only. A deterministic start has no density Jacobian.

## Decisions

None recorded

## Checks

`tests/testthat/test-backend-portability.R`, `tests/testthat/test-reliability-fixes.R`
