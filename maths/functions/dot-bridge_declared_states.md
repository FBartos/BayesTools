<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Size and support of the declared state space

Counts positive-prior states for the completeness check in [`.bridge_product_estimate()`](dot-bridge_product_estimate.md).

| | |
| --- | --- |
| Function | `.bridge_declared_states()` in [R/bridge-product.R](../../R/bridge-product.R) |
| Refers to | [`.bridge_discrete_partition()`](dot-bridge_discrete_partition.md), [`.bridge_product_estimate()`](dot-bridge_product_estimate.md) |
| Referred to by | none |
| Name also occurs in | `.bridge_product_estimate()` |

## Model and estimand of the number of states

With state law as in [`.bridge_discrete_partition()`](dot-bridge_discrete_partition.md), let $`K_j(g)`$
count positive component choices for coordinate $`j`$ at gate pattern
$`g`$, one for an ordinary law. For $`D`$ domain levels the target is

```math
N=D\sum_{g:P_G(g)>0}\prod_j K_j(g).
```

## Derivation

**Step 1.** Multiply `exact_total` by ungated counts. For each gate form products
$`a_i,b_i`$ of the on and off counts (`gate_on_mult`, `gate_off_mult`).
Independent gates contribute $`a_i I(p_i>0)+b_i I(p_i<1)`$.

**Step 2.** For a joint table sum only positive cells. With unit multiplicities
`joint$size` counts patterns per cell. For individual configurations
`.gate_sums()` implements

```math
\prod_i b_i\exp\left[\sum_{i:g_i=1}\log(a_i/b_i)\right].
```

A separate total gate multiplies each half by its own branch count.
With exchangeable gates and multiple choices the preliminary count
uses independent reference probabilities and can include forbidden patterns.

**Step 3.** Within `max_states` expand gates, filter by the joint mass, then
expand active components and domain levels. Return the actual length.
Above budget the reported count and audit use the preliminary value.

## What must not change

The count for a constrained law must exclude forbidden patterns. Training
frequencies cannot establish how many patterns the prior admits.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gate-prior.R`
* `tests/testthat/test-product-space-bridge.R`
