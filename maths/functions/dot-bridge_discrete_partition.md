<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Discrete prior mass of each visited model

Groups posterior rows for [`.bridge_product_estimate()`](dot-bridge_product_estimate.md).

| | |
| --- | --- |
| Function | `.bridge_discrete_partition()` in [R/bridge-product.R](../../R/bridge-product.R) |
| Refers to | [`.bridge_product_estimate()`](dot-bridge_product_estimate.md), [`.gate_log_mass()`](dot-gate_log_mass.md) |
| Referred to by | [`.bridge_declared_states()`](dot-bridge_declared_states.md), [`.bridge_product_estimate()`](dot-bridge_product_estimate.md) |
| Name also occurs in | `.bridge_product_estimate()` |

## Model and estimand of a model state

A state $`m=(g,c,d)`$ specifies the sampled gates, active mixture
choices and optional domain branch. For gate law $`P_G`$, independent
component choices conditional on gates and independent branch law $`P_D`$,

```math
\pi_m=P_G(g)P_D(d)\prod_{j\in J(g)}P(C_j=c_j\mid g).
```

Here $`J(g)`$ indexes the mixtures selected on either side of the gates.

## Derivation

1. [`.gate_log_mass()`](dot-gate_log_mass.md) supplies `log_prior_gate` at each distinct pattern,
   using joint gate probabilities where declared.
2. Select the on or off component probability for `log_prior_mix`. Other
   branches integrate to one. Add `log_prior_dom` to obtain `total_lp`.
3. Group identical triples by `keys` and retain one descriptor per triple.

## What must not change

Use the declared prior even for seldom visited states. Inactive component
indices do not distinguish states. Keep sampled gate patterns before any
collapse for reporting.

## Decisions

None recorded

## Checks

* `tests/testthat/test-product-space-bridge.R`
* `tests/testthat/test-gate-prior.R`
