<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reduction of Gaussian observations

Prepares the data for [`bt_gaussian_loglik()`](bt_gaussian_loglik.md), [`bt_gaussian_effects()`](bt_gaussian_effects.md) and
the likelihood in [`bt_regression()`](bt_regression.md).

| | |
| --- | --- |
| Function | `bt_gaussian()` in [R/gaussian.R](../../R/gaussian.R) |
| Refers to | [`bt::reduced::reduce()`](bt__reduced__reduce.md), [`bt_gaussian_effects()`](bt_gaussian_effects.md), [`bt_gaussian_loglik()`](bt_gaussian_loglik.md), [`bt_regression()`](bt_regression.md) |
| Referred to by | [`.sampler_rows()`](dot-sampler_rows.md), [`bt::reduced::reduce()`](bt__reduced__reduce.md), [`bt_gaussian_effects()`](bt_gaussian_effects.md), [`bt_gaussian_loglik()`](bt_gaussian_loglik.md), [`bt_gaussian_sampler()`](bt_gaussian_sampler.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md), [`bt_regression()`](bt_regression.md) |
| Name also occurs in | `.gaussian_check()`, `src/gaussian-nodes.cpp`, `src/gaussian_reduced.h` |

## Model and estimand of the Gaussian reduction

Given coefficients $`\beta`$, scale $`s>0`$ and loadings $`A`$, the model in
`man/bt_gaussian.Rd` is

```math
y=o+X\beta+s Z A z+s W^{-1/2}e,\qquad z\sim N_K(0,I),\quad e\sim N_n(0,I),
```

with independent innovations and errors. The diagonal of $`W`$ contains
positive precisions relative to $`1/s^2`$. Each group of each term has a
copy of its term's lower triangular factor in $`A`$. In the combined
design $`Z`$, a row selects its group or takes a weighted sum over groups.
The target is a fixed set of statistics sufficient to evaluate the density
of the original observations after integrating all of $`z`$, for any
$`(\beta,s,A)`$, and to recover their joint conditional law.

## Derivation

**Step 1.** For term design $`D`$ and membership matrix $`B`$, `.gaussian_members()`
gives column $`(j,g)`$ the entries $`D_{ij} B_{ig}`$. Group varies
fastest, so the factor for this block is $`A_b\otimes I`$. An ordinary
group index represents a row of indicators without storing the zeros.

**Step 2.** With `row_scale` equal to $`\sqrt{w_i}`$, form `response`
$`v=W^{1/2}(y-o)`$, $`U=W^{1/2}Z`$ and $`W^{1/2}X=QR`$.
Undo the column pivot in `R`. Keep $`r=\min(n,p)`$ columns of `Q`,
including any completion of the basis. Translation contributes unit
Jacobian and whitening contributes $`\exp(\sum_i\log w_i/2)`$.

**Step 3.** Set `projection` $`q=Q^\top v`$ and `residual` $`u=v-Qq`$.
Moving `correction` $`Q^\top u`$ from the residual into the projection
preserves $`v`$. A square `Q` leaves zero residual.
With $`\gamma=R\beta-q`$ the whitened residual before random effects is

```math
u-Q\gamma,\qquad \|u-Q\gamma\|^2=u^\top u+\gamma^\top\gamma.
```

**Step 4.** `bt_gaussian_plan()` calls `build()` with `tail` equal to $`[u,Q]`$.
Accumulating each row's products gives

```math
S=U^\top U,\qquad T=U^\top[u,Q],\qquad U^\top(u-Q\gamma)=T[1,-\gamma^\top]^\top.
```

These products, `R`, `qy`, `rss` $`=u^\top u`$, `log_weight`
$`=\sum_i\log w_i`$ and dimensions suffice for [`reduce()`](bt__reduced__reduce.md). A common
permutation of group blocks allows sparse elimination. `origin` undoes it.

## What must not change

* Keep cross-products between terms that occur in the same row.
* Scale all designs and the offset with the response. Membership weights
  enter the mean and precision weights enter the variance.
* Do not invert `R` or drop aliased directions. The density is in $`n`$ dimensions.

## Decisions

None recorded

## Checks

* Exact: `maths/checks/gaussian.wl`
* Numerical: `tests/testthat/test-maths-gaussian.R`
