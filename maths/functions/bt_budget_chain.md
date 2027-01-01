<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Standalone Gaussian budget chain

Exposes one sweep for comparison with independent integrals.

| | |
| --- | --- |
| Function | `bt_budget_chain()` in [src/budget-sweep.cpp](../../src/budget-sweep.cpp) |
| Refers to | [`bt::budget::Envelope::build()`](bt__budget__Envelope__build.md), [`bt::budget::log_parts()`](bt__budget__log_parts.md), [`bt::budget::refresh_closed()`](bt__budget__refresh_closed.md), [`bt::budget::slice()`](bt__budget__slice.md), [`bt::budget::update_fixed()`](bt__budget__update_fixed.md), [`bt_r2_coefficients()`](bt_r2_coefficients.md) |
| Referred to by | none |
| Name also occurs in | `src/budget-sweep.cpp`, `src/jags-target.cpp` |

## Model and estimand of the budget chain

For the prior in [`log_parts()`](bt__budget__log_parts.md), hold the random gates (`open`) fixed
and give fixed gates independent prior log odds `odds`. In residual
units the coefficient vector $`e`$ follows the exact direction law of
[`bt_r2_coefficients()`](bt_r2_coefficients.md), with zero blocks for closed fixed gates.
Preserve the posterior proportional to the prior times

```math
\exp(g^\top e-e^\top P e/2).
```

## Derivation

1. Read $`a,b`$ and the redistribution flag from `prior_`. Sum the
   unit concentrations for $`A`$. Apply [`update_fixed()`](bt__budget__update_fixed.md) to each
   fixed term given all the others.
2. No random variance enters this test likelihood. Draw a closed random
   part by the independence step of [`Envelope::build()`](bt__budget__Envelope__build.md) or update an open
   one by [`budget::slice()`](bt__budget__slice.md) in log length. Then use [`refresh_closed()`](bt__budget__refresh_closed.md).
   Each step preserves its conditional, hence the sweep preserves the joint.
3. Each column records the fixed gates, `f`, `h`, `e` and the cumulative
   accepted fraction of fixed length refreshes (`counts`).

## What must not change

Keep the latent amounts of closed parts. The fraction excludes gate
selection and is undefined without fixed proposals.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gaussian-sampler.R`
* `tests/testthat/test-maths-budget-gates.R`
