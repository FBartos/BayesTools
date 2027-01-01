<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Exact Gaussian block for location

`gaussian_update` uses these coefficients before reducing the effects.

| | |
| --- | --- |
| Function | `bt::rows::Conditional::gaussian_rows()` in [src/row_updates.h](../../src/row_updates.h) |
| Refers to | [`.rows_code()`](dot-rows_code.md), [`bt::reduced::reduce()`](bt__reduced__reduce.md), [`bt::reduced::weigh()`](bt__reduced__weigh.md), [`bt_row_draws()`](bt_row_draws.md) |
| Referred to by | [`bt::reduced::weigh()`](bt__reduced__weigh.md), [`bt::rows::Effects::propose()`](bt__rows__Effects__propose.md) |
| Name also occurs in | `src/latent_rows.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_updates.h` |

## Model and estimand of the conditional location block

Preserve the [`.rows_code()`](dot-rows_code.md) posterior of coefficients $`\beta`$,
innovations $`z`$ and their prior parameters given the other predictors.
For Gaussian or Student location write $`x=o+X\beta+Vz`$, where
$`V`$ includes the unit of the loadings. Given row precisions
$`W=\mathrm{diag}(w_i)`$, the likelihood is $`N(y;x,W^{-1})`$.

## Derivation

**Step 1.** [`bt_row_draws()`](bt_row_draws.md) gives `w` and `k` $`=Wy`$. For Gaussian rows
$`w_i=d_i/\sigma_i^2`$. For Student rows draw the relative precision
given the current `x` (shape and rate) and divide by $`\sigma_i^2`$.

```math
\lambda_i\mid x_i,y_i\sim\mathrm{Gamma}((\nu_i+1)/2,(\nu_i+[(y_i-x_i)/\sigma_i]^2)/2).
```

**Step 2.** For a normal prior block $`\beta\sim N(m,P^{-1})`$ put
$`D=[X,V]`$, $`H=\mathrm{diag}(P,I)+D^\top WD`$ and
$`h=[(Pm)^\top,0]^\top+D^\top(k-Wo)`$. Completing the square gives
$`(\beta,z)\mid\cdots\sim N(H^{-1}h,H^{-1})`$. Otherwise multiply
the specified prior by the same likelihood and innovation density.

**Step 3.** [`bt::reduced::reduce()`](bt__reduced__reduce.md) integrates $`z`$. Equivalently, with
$`r=y-o-X\beta`$ and $`M=I+V^\top WV`$, the marginal score is

```math
\ell=-\tfrac12[n\log(2\pi)-\log|W|+\log|M|+r^\top(W-WVM^{-1}V^\top W)r].
```

**Step 4.** After the marginal sweep, `gate_steps` weights each random gate
state by its graph prior times $`e^\ell`$. `draw_effects()` restores
$`z\sim N(M^{-1}V^\top Wr,M^{-1})`$ at the final state. This
preserves the joint law. Discarding the precisions recovers Student rows.

## What must not change

With `average` $`s`$, `gaussian_update` sends $`s^2(k,w)`$ to
[`bt::reduced::weigh()`](bt__reduced__weigh.md) with loadings in units of $`s`$. Retain
the response square and $`-n\log s`$ when changing that scale.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-maths-likelihood-kernels.R`
* `tests/testthat/test-maths-row-gates.R`
