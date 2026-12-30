<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Exploration of discrete posterior states

Checks the held-out chains for [`.bridge_product_estimate()`](dot-bridge_product_estimate.md).

| | |
| --- | --- |
| Function | `.bridge_discrete_diagnostics()` in [R/bridge-product.R](../../R/bridge-product.R) |
| Refers to | [`.bridge_product_estimate()`](dot-bridge_product_estimate.md), [`bt_chain_stats()`](bt_chain_stats.md), [`bt_mean_mcse()`](bt_mean_mcse.md) |
| Referred to by | [`.bridge_product_estimate()`](dot-bridge_product_estimate.md) |
| Name also occurs in | `.bridge_product_estimate()` |

## Model and estimand of state occupancy and mixing

For posterior states $`M_t`$ and a level or joint state event $`E`$,
the occupancy is $`P(M_t\in E\mid y)=E[I(M_t\in E)\mid y]`$.
The target calibration of the mixing thresholds is Not stated.

## Derivation

**Step 1.** Check visited levels on all draws. On held-out rows count changes
between successive keys within each chain. Flag a varying axis with
no within-chain changes. Inspect gate-on indicators, individual component
codes, domain levels and full keys for varying states.

**Step 2.** For multiple chains compute indicator means $`u_j`$. Flag a zero
against any mean at least 0.10. Skip the remaining checks for pooled
occupancy outside $`[0.01,0.99]`$ with range below 0.05.

**Step 3.** For equal chain length $`n`$, let $`W`$ average the within-chain
sample variances and $`B=n\,\mathrm{var}(u_j)`$. Compare estimated
marginal and within-chain variances and match the mean error to iid draws.

```math
\widehat R=\sqrt{[(n-1)W+B]/(nW)},\qquad \mathrm{ESS}=\mathrm{var}(I)/\mathrm{MCSE}(\bar I)^2.
```

Use [`bt_mean_mcse()`](bt_mean_mcse.md) on the full indicator timeline. Zero within
variance gives infinity if means differ, one otherwise. Ignore
unavailable or zero errors in the minimum.

**Step 4.** Require no disagreement or stuck axis, at least one transition if
multiple keys occur, `max_rhat` at most 1.15 and `min_ess` at least 10.
The maximum starts at one. An empty minimum passes and is reported as missing.

## What must not change

Marginal checks remain necessary when joint keys are rare. The occupancy
ratio here differs from the corrected diagnostic in [`bt_chain_stats()`](bt_chain_stats.md).

## Decisions

None recorded

## Checks

* `tests/testthat/test-astra-final-fixes.R`
* `tests/testthat/test-product-space-bridge.R`
