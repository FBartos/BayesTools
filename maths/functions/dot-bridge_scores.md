<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Normal and Warp-III log density ratios

Scores both held-out draws and proposals for [`.bridge_solve()`](dot-bridge_solve.md).

| | |
| --- | --- |
| Function | `.bridge_scores()` in [R/bridge-score.R](../../R/bridge-score.R) |
| Refers to | [`.bridge_solve()`](dot-bridge_solve.md), [`.bridge_space()`](dot-bridge_space.md) |
| Referred to by | [`.bridge_estimate()`](dot-bridge_estimate.md), [`.bridge_forward()`](dot-bridge_forward.md), [`.bridge_log_target()`](dot-bridge_log_target.md), [`.bridge_product_estimate()`](dot-bridge_product_estimate.md) |
| Name also occurs in | `.bridge_estimate()`, `.bridge_product_estimate()` |

## Model and estimand of the bridge score

Let $`f`$ be the joint density of data and free coordinates and
$`x=T^{-1}(\mu+wA)`$ the inverse map from [`.bridge_space()`](dot-bridge_space.md).
The normal bridge compares the induced joint density $`F(w)`$ with
$`\phi_d(w)`$. A hypothetical independent fair sign gives the Warp-III
numerator $`[F(w)+F(-w)]/2`$. Both numerators integrate to $`Z`$.

## Derivation

**Step 1.** At $`z=\mu+wA`$, `.bridge_score_piece()` forms `primary` as
$`a(z)=\log f(x)+\log|\det D T^{-1}(z)|`$. Use original `x`
where available. Hence $`F(w)=\exp[a(z)]|\det A|`$.

**Step 2.** Reflection sends $`z`$ to $`2\mu-z`$. For Warp-III let `secondary`
be $`a(2\mu-z)`$ and $`M`$ the larger log value. Replace `primary` by

```math
M+\log(1+\exp(-|a(z)-a(2\mu-z)|))-\log 2.
```

Reflection has unit absolute determinant. A zero primary target density
rejects a posterior draw. If the target vanishes at both reflections
of a proposal, its log score is $`-\infty`$.

**Step 3.** Add `space$log_det` and subtract the standard normal log density by
adding $`[d\log(2\pi)+\sum_j w_j^2]/2`$. The warped ratio is even,
so the code evaluates both reflections without drawing a sign.

## What must not change

Average densities before taking logs. Recompute the support Jacobian at
the reflection and keep one score per original draw.

## Decisions

None recorded

## Checks

* `maths/checks/bridge-identities.wl`
* `tests/testthat/test-bridge-native.R`
* `tests/testthat/test-maths-evidence.R`
