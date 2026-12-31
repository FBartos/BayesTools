<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Independent prior coordinates for a structured bridge

[`bt_bridge()`](bt_bridge.md) and its model-specific branches integrate in the coordinates
of the prior generators. `.bridge_coefficients()` reverses the map.

| | |
| --- | --- |
| Function | `.structured_bridge()` in [R/structured-bridge.R](../../R/structured-bridge.R) |
| Refers to | [`.bridge_log_target()`](dot-bridge_log_target.md), [`bt_bridge()`](bt_bridge.md), [`prior_g()`](prior_g.md), [`prior_ordered()`](prior_ordered.md), [`prior_regularized()`](prior_regularized.md) |
| Referred to by | [`.bridge_binding()`](dot-bridge_binding.md), [`bt_structured_rng()`](bt_structured_rng.md), [`prior_regularized()`](prior_regularized.md) |
| Name also occurs in | `.bridge_binding()`, `.bridge_state_binding()` |

## Model and estimand of the structured evidence

Given the active units, write $`u`$ for their independent sources and
$`h(u)`$ for the coefficients passed to the joint likelihood. The target is

```math
Z=\int L(y\mid h(u))\prod_j p_j(u_j)\,du.
```

Each distinct total, allocation and scale occurs once. A fixed source has
unit point mass. Unused sources integrate to one.

## Derivation

**Step 1.** For a Dirichlet allocation $`p`$ of length $`K`$, set
$`r_j=\sum_{i=j}^K p_i`$, $`v_j=p_j/r_j`$ for $`j<K`$.
Thus $`p_j=v_j\prod_{i<j}(1-v_i)`$ and $`p_K=r_K`$.
The derivative of the first $`K-1`$ shares in the fractions is triangular
with diagonal $`r_j`$. In the Dirichlet density of [`prior_ordered()`](prior_ordered.md),
each $`1-v_j`$ occurs in all later shares and all later diagonal entries.
With $`a_j=\alpha_j`$, $`b_j=\sum_{i>j}\alpha_i`$, this gives

```math
p(v)=\prod_{j<K}\frac{v_j^{a_j-1}(1-v_j)^{b_j-1}}{B(a_j,b_j)}.
```

The beta constants telescope since $`b_j=a_{j+1}+b_{j+1}`$ for $`j<K-1`$.

**Step 2.** `values` stores `stored_logits` or $`t_j=\log p_j-\log r_{j+1}`$.
Since $`dv_j/dt_j=v_j(1-v_j)`$, [`.bridge_log_target()`](dot-bridge_log_target.md) adds

```math
a_j\log v_j+b_j\log(1-v_j)-\log B(a_j,b_j).
```

`mapping` keeps the `sticks` once per shared allocation. The inverse uses
both logistic tails, then multiplies the indexed shares by the total.
A fixed zero total needs no sticks of its own.

**Step 3.** For an active Gaussian unit of dimension $`d`$, let $`s`$ be `scale`
including the multiplier from [`prior_regularized()`](prior_regularized.md). Set $`R=I`$,
or for [`prior_g()`](prior_g.md) take $`R^\top R=G`$ on `open` and
$`s=\sqrt{g}\,m`$ for multiplier $`m`$. The change of variables is

```math
z=R\beta/s,\qquad \beta=sR^{-1}z,\qquad |\det D_z\beta|=s^d/\det R.
```

This cancels the scale and determinant in the coefficient density,
leaving $`(2\pi)^{-d/2}\exp(-z^\top z/2)`$. Squaring the monitored
root recovers `shared_g`. The prior is assigned directly to $`g`$.

**Step 4.** `free` retains the declared scale, slab variance, local and total laws.
The inverse multiplies by the conditional SD or uses `.gram_whiten()`,
then selects `mapping$output` in likelihood order.

## What must not change

Use the active Gram submatrix before inversion. Never score a redundant
share or add a physical coefficient Jacobian to the likelihood.

## Decisions

None recorded

## Checks

`maths/checks/factor-maps-structured.wl`, `maths/checks/factor-maps.wl`,
`tests/testthat/test-maths-factor-maps.R`, `tests/testthat/test-maths-factor-maps-basis.R`
and `tests/testthat/test-structured-bridge.R`.
