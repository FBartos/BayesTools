<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integration measure within one state

Selects the free coordinates used by [`.bridge_log_target()`](dot-bridge_log_target.md) and the proposal.

| | |
| --- | --- |
| Function | `.bridge_state_binding()` in [R/bridge-product.R](../../R/bridge-product.R) |
| Uses | `.bridge_error()`, [`.law_context()`](dot-law_context.md), `.sparse_beta()`, [`.structured_bridge()`](dot-structured_bridge.md), `.valid_ids()` |
| Used by | `.bridge_inspect_declared_state()`, [`.bridge_product_estimate()`](dot-bridge_product_estimate.md) |

## Model and estimand of conditional state evidence

Given state $`m`$, let $`x`$ contain its independent continuous
sources, $`a_m`$ its point values and $`h_m`$ the map to physical coefficients.
The conditional marginal likelihood is

```math
Z_m=\int L_m(y\mid h_m(x,a_m))\prod_j\pi_{jm}(x_j)\,dx.
```

The likelihood includes the normalized integral over any removed auxiliaries.

## Derivation

1. Resolve each gate and mixture component before choosing its law. Bind
   non-aliased sources and retained auxiliaries to `block`. Append the
   domain coordinates and use the active structured units to recover
   independent primitives.
2. Integrating a point law evaluates the integrand at its location.
   Move those columns into `constants`. Restore monitored beta logits
   from `chains_raw` and give them real bounds. Their densities include
   the logistic Jacobian in [`.bridge_log_target()`](dot-bridge_log_target.md).
3. Batch matching scalar laws in `groups` without changing the product.
   `.bridge_inspect_declared_state()` can bind empty rows to identify
   point states. An active structured unit gives a positive dimension
   flag there, without constructing its binding.

## What must not change

Fixing a gate does not imply a point null. A continuous null still
needs its own density. Keep the discrete mass outside $`Z_m`$.

## Decisions

None recorded

## Checks

* `tests/testthat/test-product-space-bridge.R`
* `tests/testthat/test-structured-bridge.R`
