<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Unconstrained bridge coordinates

Maps posterior draws for [`.bridge_space()`](dot-bridge_space.md) and supplies the inverse map and volume
factor used by [`.bridge_scores()`](dot-bridge_scores.md).

| | |
| --- | --- |
| Function | `.bridge_forward()` in [R/bridge-space.R](../../R/bridge-space.R) |
| Refers to | [`.bridge_scores()`](dot-bridge_scores.md), [`.bridge_space()`](dot-bridge_space.md) |
| Referred to by | [`.bridge_estimate()`](dot-bridge_estimate.md), [`.bridge_space()`](dot-bridge_space.md) |
| Name also occurs in | `.bridge_estimate()`, `.bridge_product_estimate()`, `.bridge_rank()` |

## Model and estimand of the transformed joint density

Let $`f(x)=p(y\mid x)\pi(x)`$ be the joint density on open coordinate
intervals $`(l_j,u_j)`$. We need the same marginal likelihood in real
coordinates $`z=T(x)`$. Its integrand is

```math
f_z(z)=f(T^{-1}(z))\prod_j |dx_j/dz_j|.
```

## Derivation

**Step 1.** With no finite bound use $`z=x`$, derivative one. With one finite
endpoint $`a`$, put $`z=\log|x-a|`$. Then $`x=a\pm e^z`$,
plus for a lower bound and minus for an upper bound. Both give log
absolute derivative $`z`$.

**Step 2.** With two finite bounds solve $`e^z=(x-l)/(u-x)`$ for $`x`$.
For $`S(z)=1/(1+e^{-z})`$, `.bridge_inverse()` uses the nearer bound.

```math
x=l+(u-l)S(z)=u-(u-l)S(-z),\qquad dx/dz=(u-l)S(z)S(-z).
```

**Step 3.** The derivative matrix is diagonal. `.bridge_log_jacobian()` adds the
log absolute derivatives across columns, including $`\log(u-l)`$.

## What must not change

Use the derivative of the inverse. Already unbounded logits pass through unchanged.

## Decisions

None recorded

## Checks

* `maths/checks/bridge-identities.wl`
* `tests/testthat/test-bridge-native.R`
* `tests/testthat/test-maths-evidence.R`
