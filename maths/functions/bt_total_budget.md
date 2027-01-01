<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Division of a total variance between regression terms and a residual

Binds a prior of the total SD and [`prior_R2()`](prior_R2.md) to a design. [`bt_regression()`](bt_regression.md)
uses the result in place of separate priors of coefficients and residual SD.

| | |
| --- | --- |
| Function | `bt_total_budget()` in [R/total-budget.R](../../R/total-budget.R) |
| Refers to | [`.r2_basis()`](dot-r2_basis.md), [`bt_design()`](bt_design.md), [`bt_explained_variance()`](bt_explained_variance.md), [`bt_program()`](bt_program.md), [`bt_regression()`](bt_regression.md), [`bt_total_budget_draws()`](bt_total_budget_draws.md), [`prior_R2()`](prior_R2.md) |
| Referred to by | [`.budget_factor()`](dot-budget_factor.md), [`.budget_range()`](dot-budget_range.md), [`.budget_share_density()`](dot-budget_share_density.md), [`.linear_states()`](dot-linear_states.md), [`.r2_basis()`](dot-r2_basis.md), [`.realized_share_density()`](dot-realized_share_density.md), [`.realized_total_density()`](dot-realized_total_density.md), [`.removed_density()`](dot-removed_density.md), [`.removed_residual()`](dot-removed_residual.md), [`.simulate_budget_contrast()`](dot-simulate_budget_contrast.md), [`bt_linear_density()`](bt_linear_density.md), [`bt_model_inclusion()`](bt_model_inclusion.md), [`bt_prior_draws()`](bt_prior_draws.md), [`bt_tail_index()`](bt_tail_index.md), [`bt_total_budget_density()`](bt_total_budget_density.md), [`bt_total_budget_draws()`](bt_total_budget_draws.md), [`bt_total_budget_line()`](bt_total_budget_line.md), [`bt_total_budget_part()`](bt_total_budget_part.md), [`bt_total_budget_plan()`](bt_total_budget_plan.md), [`bt_total_budget_polar()`](bt_total_budget_polar.md), [`bt_total_budget_share()`](bt_total_budget_share.md), [`bt_total_budget_total()`](bt_total_budget_total.md), [`prior_R2()`](prior_R2.md) |
| Name also occurs in | `bt_model_inclusion()`, `bt_regression()`, `bt_total_budget_density()`, `bt_total_budget_draws()`, `bt_total_budget_line()`, `bt_total_budget_part()`, `bt_total_budget_share()`, `bt_total_budget_total()` |

## Model and estimand of the divided total variance

The total SD $`T`$ has the prior `total` and a point at zero with
probability one minus `total_inclusion`. Independently, the share
$`R\in(0,1)`$ has the prior `total` of [`prior_R2()`](prior_R2.md), and
$`\phi\sim\mathrm{Dirichlet}(\alpha)`$ divides it between the terms
$`j=1,\ldots,k`$. Let $`M_j`$ be the variance matrix of the columns of term
$`j`$ over the rows of the design, but with equal weights of all levels of a factor with
meandif or orthonormal contrasts ([`.r2_basis()`](dot-r2_basis.md)), $`u_j`$ a uniform
direction on the unit sphere of its $`d_j`$ columns, and $`g_j`$ its
inclusion. Under absorption

```math
V_j=T^2R\,g_j\phi_j,\qquad \beta_j=\sqrt{V_j}\,M_j^{-1/2}u_j,\qquad \tau^2=T^2-\sum_jV_j.
```

Under redistribution $`g_j\phi_j/\sum_lg_l\phi_l`$ replaces $`g_j\phi_j`$
if a term is open. So $`\beta_j^\top M_j\beta_j=V_j`$ exactly, and
$`\tau`$ is the residual SD. Under removal $`\tau^2=T^2(1-R)`$ whatever terms are open,
and the variance $`T^2R\sum_j(1-g_j)\phi_j`$ of the closed terms leaves the model. $`T`$
is then the total of the model with all terms, and the realized total
$`T_*=\sqrt{\sum_jV_j+\tau^2}`$ is smaller with a closed term. With unequal weights of the levels in the data, the variance
of such a term over the rows, as in [`bt_explained_variance()`](bt_explained_variance.md), can differ from $`V_j`$.
The sum of $`V_j`$ leaves out the covariances
between the terms. With a unit variance $`c(\psi)`$ of other parameters
$`\psi`$, $`c(\psi)\tau^2`$ replaces $`\tau^2`$.
At $`T=0`$ all coefficients and $`\tau`$ are zero.

## Derivation

1. `.budget_plan()` writes the definitions above as JAGS code. A Dirichlet
   vector comes from [`bt_program()`](bt_program.md). A direction is a sign for one column and
   $`z/\lVert z\rVert`$ with independent standard normal $`z`$ otherwise.
2. `map` $`=M_j^{-1/2}`$ is the inverse Cholesky factor of [`.r2_basis()`](dot-r2_basis.md),
   so that $`\beta_j^\top M_j\beta_j=V_ju_j^\top u_j=V_j`$.
3. For $`T>0`$ and open terms $`S`$, $`(\beta,\tau)`$ and the realized total
   $`T_*`$, which is $`T`$ except under removal, the realized
   share $`R^*=\sum_jV_j/T_*^2>0`$, its division $`V_j/\sum_lV_l`$ and the directions
   of the terms in $`S`$ determine each other. The shares and directions of closed
   terms do not affect the model and are integrated out. The coefficients and
   $`\tau`$ are therefore the coordinates of the model, and
   [`bt_total_budget_draws()`](bt_total_budget_draws.md) recovers $`T_*`$ and $`R^*`$. With a unit variance
   all of this is given $`\psi`$.
4. `.budget_gate_prior()` joins the gates if the total can be zero, if all terms
   share an inclusion rate, or with dilution. Otherwise they are independent.

## What must not change

The prior of $`T`$ does not depend on the terms, their number or their
gates. By default the residual absorbs the share of an excluded term, so that the total and the
included terms keep their priors. Under removal the residual SD and the included terms keep
theirs, and the total does not. The covariances between terms are not part of
$`T`$.

## Decisions

`2026-12-31-heterogeneity-prior-is-the-total`, `2026-12-31-factor-share-of-r2-priors`

## Checks

* `tests/testthat/test-total-budget.R`
* `maths/checks/total-budget.py`
