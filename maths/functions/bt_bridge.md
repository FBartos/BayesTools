<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Evidence of a declared model

Combine the joint likelihood with each declared prior once.

| | |
| --- | --- |
| Function | `bt_bridge()` in [R/bridge.R](../../R/bridge.R) |
| Refers to | [`.bridge_binding()`](dot-bridge_binding.md), [`.bridge_estimate()`](dot-bridge_estimate.md), [`.bridge_product_estimate()`](dot-bridge_product_estimate.md) |
| Referred to by | [`.bridge_product_estimate()`](dot-bridge_product_estimate.md), [`.compile_model()`](dot-compile_model.md), [`.structured_bridge()`](dot-structured_bridge.md), [`bt_jags_target()`](bt_jags_target.md) |
| Name also occurs in | `bridge_sampler.bt_fit()`, `src/gaussian-nodes.cpp` |

## Model and estimand of fitted-model evidence

For state mass $`p_m`$, retained sources $`x`$, marginalized
auxiliaries $`v`$ and observation likelihood $`L_m`$, estimate

```math
\log Z=\log\sum_m p_m\int I_m(x)\prod_j\pi_{mj}(x_j)\,dx.
```

The score includes the product $`F_m`$ of any replacement factors.

```math
I_m(x)=\int L_m(y\mid x,v)F_m(y,x,v)\pi_m(v\mid x)\,dv.
```

For proper normalized laws and $`F_m=1`$, this is log marginal
likelihood. An improper law with kernel $`k_j`$ stands for
$`C_j k_j`$. The reported value uses $`C_j=1`$ and has an
unknown additive constant $`\sum_j\log C_j`$ on the log scale.

## Derivation

1. A replacement declared in `improper` has kernel $`k_j F_j`$
   in the sampling program. The bridge still assigns $`k_j`$.
   Return $`\log I_m(x)`$ from `log_likelihood`. Only factors
   independent of $`v`$ can leave the integral. Keep constants too.
2. Without gates, scalar mixtures or `discrete`, [`.bridge_binding()`](dot-bridge_binding.md)
   supplies the plan for [`.bridge_estimate()`](dot-bridge_estimate.md). Otherwise use
   [`.bridge_product_estimate()`](dot-bridge_product_estimate.md) even for one declared state.
3. Multiply the raw gate mass, selected mixture probabilities and domain
   mass to get $`p_m`$. Sum fully enumerated point models exactly.
   Otherwise include the state prior-to-proposal mass ratio in the
   scores of both bridge samples.
4. `.mark_improper()` records the sorted IDs and laws of improper prior
   owners and auxiliaries from `.improper_priors()` for `.evidence_rows()`.

## What must not change

The unknown constants cancel only for shared improper measures in the
same units. Names alone cannot establish that the units or factors agree.
The comparison check misses improper laws supplied through `extra`.

## Decisions

None recorded

## Checks

`tests/testthat/test-jeffreys.R`, `tests/testthat/test-product-space-bridge.R`
and `tests/testthat/test-maths-regression.R`
