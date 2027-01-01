<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Bridge integral in unconstrained coordinates

Train a Gaussian proposal and estimate the normalizing constant on held-out draws.

| | |
| --- | --- |
| Function | `.bridge_estimate()` in [R/bridge.R](../../R/bridge.R) |
| Refers to | [`.bridge_forward()`](dot-bridge_forward.md), [`.bridge_log_target()`](dot-bridge_log_target.md), [`.bridge_scores()`](dot-bridge_scores.md), [`.bridge_solve()`](dot-bridge_solve.md), [`.bridge_space()`](dot-bridge_space.md) |
| Referred to by | [`bt_bridge()`](bt_bridge.md), [`bt_bridge_draws()`](bt_bridge_draws.md) |
| Name also occurs in | `bt_bridge()`, `bt_bridge_draws()` |

## Model and estimand of the continuous bridge

Let $`f(x)`$ be the joint density assembled by [`.bridge_log_target()`](dot-bridge_log_target.md)
from `target`, with respect to the free coordinates in `plan$block`.
Given posterior chains with density $`f/Z`$, estimate $`\log Z`$
where $`Z=\int f(x)\,dx`$. With no free coordinates,
`.bridge_integrand()` gives the exact log value.

## Derivation

**Step 1.** `.bridge_split()` takes the first $`\mathrm{round}(n/2)`$ rows of
each length-$`n`$ chain for `training` and reserves the rest as `held`.
[`.bridge_space()`](dot-bridge_space.md) fits the row map $`z=\mu+wA`$ on training rows
transformed by [`.bridge_forward()`](dot-bridge_forward.md), with $`A`$ the triangular
factor times the diagonal matrix of column SDs.

**Step 2.** Write $`x=T^{-1}(z)`$ and $`S(z)=1/(1+e^{-z})`$. The inverse
derivative in absolute value is one on the real line, $`e^z`$
for $`x=a\pm e^z`$ at a single bound, and
$`(u-l)S(z)S(-z)`$ for $`x=l+(u-l)S(z)`$ on a finite interval.
The diagonal derivatives and affine determinant give

```math
g(w)=f(T^{-1}(z))\,|\det A|\prod_j |dx_j/dz_j|,\qquad \int g(w)\,dw=Z.
```

**Step 3.** Use $`G=g`$ for the normal method. Warp-III uses
$`G(w)=[g(w)+g(-w)]/2`$, also of integral $`Z`$ by reflection.
Its score is even, so either sign of each held-out draw suffices.
For dimension $`d`$, [`.bridge_scores()`](dot-bridge_scores.md) returns

```math
\log(G(w)/q(w))=\log G(w)+[d\log(2\pi)+ww^\top]/2,\qquad q=\mathrm{N}_d(0,I).
```

**Step 4.** Generate as many independent `reference` rows from $`q`$ as held-out
rows. At the true $`Z`$, both expectations below integrate
$`Gq/(G+Zq)`$. [`.bridge_solve()`](dot-bridge_solve.md) equates the two sample means.

```math
E_q[G/(G+Zq)]=E_{G/Z}[Zq/(G+Zq)].
```

**Step 5.** Reuse `posterior` and redraw `proposal` for each repetition. Return
the median of `record$logml`. `.bridge_repetitions()` requires finite
estimates and flags evidence for use only if all repetitions converge
within budget and pass the sampling checks.

## What must not change

Use the same transformation on both samples. Each saved beta logit
already includes its probability Jacobian in the prior score.

## Decisions

None recorded

## Checks

`maths/checks/bridge-identities.wl` and `tests/testthat/test-maths-regression.R`
