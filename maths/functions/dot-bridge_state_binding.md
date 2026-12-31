<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integration measure within one state

Selects the free coordinates used by [`.bridge_log_target()`](dot-bridge_log_target.md) and the proposal.

| | |
| --- | --- |
| Function | `.bridge_state_binding()` in [R/bridge-product.R](../../R/bridge-product.R) |
| Refers to | [`.bridge_log_target()`](dot-bridge_log_target.md) |
| Referred to by | [`.bridge_product_estimate()`](dot-bridge_product_estimate.md) |
| Name also occurs in | `.bridge_inspect_declared_state()`, `.bridge_product_estimate()` |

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
   the logistic Jacobian in [`.bridge_log_target()`](dot-bridge_log_target.md). Logits require an
   untruncated beta law. Binding fails for a missing declared monitor
   or a sparse beta in a scalar mixture, which lacks the raw logit.
3. Batch matching scalar laws in `groups` without changing the product.
   `.bridge_inspect_declared_state()` binds zero rows to count
   free columns. For active structured units it returns dimension one
   without a binding, which can hide a point state and prevents the
   audit from calling `state_log_evidence` for an unvisited state.

## What must not change

Fixing a gate does not imply a point null. A continuous null still
needs its own density. Keep the discrete mass outside $`Z_m`$.

## Decisions

None recorded

## Checks

* `tests/testthat/test-product-space-bridge.R`
* `tests/testthat/test-structured-bridge.R`
