<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integration of the Gaussian group effects

Builds the state used by [`bt_gaussian_loglik()`](bt_gaussian_loglik.md), [`quadratic()`](bt__reduced__quadratic.md) and the
JAGS reduction node. The same algebra applies to [`bt_latent_gaussian()`](bt_latent_gaussian.md).

| | |
| --- | --- |
| Function | `bt::reduced::reduce()` in [src/gaussian_reduced.h](../../src/gaussian_reduced.h) |
| Refers to | [`bt::reduced::quadratic()`](bt__reduced__quadratic.md), [`bt_gaussian()`](bt_gaussian.md), [`bt_gaussian_loglik()`](bt_gaussian_loglik.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md) |
| Referred to by | [`bt::ReducedSampler::condition()`](bt__ReducedSampler__condition.md), [`bt::reduced::quadratic()`](bt__reduced__quadratic.md), [`bt::rows::Conditional::gaussian_rows()`](bt__rows__Conditional__gaussian_rows.md), [`bt_gaussian()`](bt_gaussian.md), [`bt_gaussian_loglik()`](bt_gaussian_loglik.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md) |
| Name also occurs in | `bt_gate_dilution()`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_reduced.h`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the reduced quadratic

For $`z\sim N_K(0,I)`$, `man/bt_gaussian.Rd` specifies the response
$`y=o+X\beta+sZA z+e`$, with independent
$`e\sim N_n(0,s^2W^{-1})`$. The target is the quadratic and log
determinant left by integrating the conditional likelihood over $`z`$
at fixed loadings $`A`$, before evaluation at $`\beta,s`$.
For augmented rows the same target uses their current Gaussian kernel.

## Derivation

**Step 1.** With [`bt_gaussian()`](bt_gaussian.md) take $`\gamma=R\beta-q`$, $`G=I`$, $`c=0`$.
With [`bt_latent_gaussian()`](bt_latent_gaussian.md) take $`\gamma=\beta`$ and use its
`G`, `c` and `rss`. In both cases put $`T=[T_0,T_1]`$ and

```math
D_0=\mathrm{rss}-2c^\top\gamma+\gamma^\top G\gamma,\quad b=A^\top(T_0-T_1\gamma).
```

Expanding the conditional kernel and standard normal exponent gives

```math
-2\log K=D_0/s^2-2z^\top b/s+z^\top Mz,\quad M=I+A^\top S A.
```

**Step 2.** `unpack_loadings()` repeats each factor over its groups. In elimination
order `factorize()` starts block $`ij`$ at $`M_{ij}`$, subtracts
$`\sum_{k<j} L_{ik}L_{jk}^\top`$, factors the diagonal remainder
and solves the other blocks against $`L_{jj}^\top`$.
Thus $`M=LL^\top`$ and `logdet` sums the log pivots
$`2\sum_j\log L_{jj}`$ over scalar diagonals.

**Step 3.** `project_loadings()` and `solve_forward()` form
$`[h_0,H]=L^{-1}A^\top T`$ in `rhs`. Complete the square in
$`L^\top z-(h_0-H\gamma)/s`$. Integrating with the prior
normalizer contributes $`|M|^{-1/2}`$. The remaining numerator is

```math
D=D_0-\|h_0-H\gamma\|^2=C+2l^\top\gamma+\gamma^\top B\gamma.
```

**Step 4.** `gram` holds the cross-products of `rhs`. Store

```math
B=G-H^\top H,\qquad l=H^\top h_0-c,\qquad C=\mathrm{rss}-h_0^\top h_0
```

as the lower triangle by row, `linear` and `constant[0]`, followed
by $`\log|M|`$ in `constant[1]`. Empty effects give zero corrections.

## What must not change

* The prior supplies the identity in $`M`$, even when a loading is zero.
* Keep the positive cross term for $`\gamma=R\beta-q`$.
  The residual scale enters after reduction.

## Decisions

None recorded

## Checks

* Exact: `maths/checks/gaussian.wl`
* Numerical: `tests/testthat/test-maths-gaussian.R`
