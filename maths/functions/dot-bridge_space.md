<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian proposal from the training draws

Fits the map between standard normal draws and the coordinates of [`.bridge_forward()`](dot-bridge_forward.md).

| | |
| --- | --- |
| Function | `.bridge_space()` in [R/bridge-space.R](../../R/bridge-space.R) |
| Refers to | [`.bridge_forward()`](dot-bridge_forward.md) |
| Referred to by | [`.bridge_estimate()`](dot-bridge_estimate.md), [`.bridge_forward()`](dot-bridge_forward.md), [`.bridge_product_estimate()`](dot-bridge_product_estimate.md), [`.bridge_scores()`](dot-bridge_scores.md) |
| Name also occurs in | `.bridge_estimate()`, `.bridge_product_estimate()` |

## Model and estimand of the Gaussian reference

For transformed training draws $`z_i`$ from a posterior, approximate their
law by $`N_d(\mu,\Sigma)`$ matching the sample mean and covariance.
For row vectors, find $`A`$ such that $`z=\mu+wA`$ for $`w\sim N_d(0,I)`$.

## Derivation

**Step 1.** `.bridge_standardize()` subtracts column means (`center`). For a centered
column $`v`$, with $`a=\max_i|v_i|>0`$, its SD is
$`s=a\sqrt{\sum_i(v_i/a)^2/(n-1)}`$. Divide by these SDs (`spread`)
to get `scale$values`, denoted by $`U`$. `.bridge_rank()` checks both
original and transformed centered columns by QR, with rank at most $`n-1`$.

**Step 2.** Let $`D=\mathrm{diag}(s_j)`$. The upper Cholesky factor `factor` is $`R`$.

```math
R^\top R=U^\top U/(n-1),\qquad \Sigma=D R^\top R D=(RD)^\top(RD).
```

**Step 3.** `.bridge_unwhiten()` uses $`A=RD`$. `.bridge_whiten()` solves
$`R^\top w^\top=D^{-1}(z-\mu)^\top`$. By triangularity,

```math
\log|\det A|=\sum_j(\log s_j+\log R_{jj}).
```

## What must not change

Fit only on training rows. Both populations use the same center, factor and `log_det`.

## Decisions

None recorded

## Checks

* `tests/testthat/test-bridge-native.R`
* `tests/testthat/test-maths-evidence.R`
