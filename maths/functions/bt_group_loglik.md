<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Marginal log likelihood of a whole group

Computes scores for leave-one-group-out prediction under the five
families of [`bt_latent_gaussian()`](bt_latent_gaussian.md).

| | |
| --- | --- |
| Function | `bt_group_loglik()` in [R/gaussian.R](../../R/gaussian.R) |
| Refers to | [`.hermite_rule()`](dot-hermite_rule.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md) |
| Referred to by | [`.hermite_rule()`](dot-hermite_rule.md), [`bt::reduced::GroupQuadrature::integrate()`](bt__reduced__GroupQuadrature__integrate.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md) |
| Name also occurs in | `src/gaussian-nodes.cpp`, `src/group_quadrature.h`, `src/jags-target.cpp` |

## Model and estimand of a group score

For one parameter draw let $`\eta`$ contain the offset and all effects
held fixed. Each integrated term has independent standard normal
innovations and coefficient covariance $`L_b L_b^\top`$. Stack
$`F=[Z_1 L_1,\ldots,Z_B L_B]`$. Given $`z\sim N(0,I)`$, rows are
independent with predictor $`x_i=\eta_i+F_i z`$. Use the normalized
binomial logit or probit, Poisson or negative binomial log mean, or
Student location density $`f_i`$ of [`bt_latent_gaussian()`](bt_latent_gaussian.md).
The target in `man/bt_group_loglik.Rd` is

```math
\ell_g=\log\int\varphi(z)\prod_{i\in g} f_i(y_i\mid\eta_i+F_i z)\,dz,
```

where $`\varphi`$ is the joint standard normal density.

## Derivation

**Step 1.** The native `bt_group_loglik` builds `F` for the supplied group.
`compress` represents its rows in an orthonormal basis of their span.
This preserves $`FF^\top`$ up to discarding residuals with squared
norm at most $`10^{-20}`$ times the largest original squared row norm.
At rank $`r=0`$ sum the row log densities. Rank above four raises
`bt_quadrature_unavailable`.

**Step 2.** Write $`l_i=\log f_i`$ and
$`h(z)=\sum_i l_i(x_i)-\|z\|^2/2`$. `find_mode` starts at zero
and steps along $`H^{-1}(F^\top l'-z)`$, halving to avoid a decrease.
Use $`H=I+F^\top\mathrm{diag}(v_i)F`$, where $`v_i=-l_i''`$
except that Student rows use the positive expected precision
$`v_i=(a+1)/(as^2+(y_i-x_i)^2)`$ at shape $`a`$ and scale $`s`$.

**Step 3.** At the resulting center $`m`$, factor $`H=DD^\top`$. Set
$`C=D^{-\top}`$ (`C_`) and $`z=m+Ct`$. The Jacobian is
$`\prod_j D_{jj}^{-1}`$. Dividing by the standard normal density
of $`t`$ cancels $`(2\pi)^{-r/2}`$. With product weights from
[`.hermite_rule()`](dot-hermite_rule.md) and one center, `integrate` approximates the score by

```math
-\sum_j\log D_{jj}+\log\sum_t w_t\exp[h(m+Ct)+\|t\|^2/2].
```

`constant` collects the Jacobian and row terms independent of the
predictor, including combinatorial and shape factors. `sum_rule`
groups equal powers before taking logs. If it returns `NaN`, sum the
same rule directly. Student rows can have several modes. Then
`divide` splits the integrand between the centers that `centers` finds
and uses this rule for each part.

**Step 4.** `.group_nodes` gives 15, 11, 7 or 5 nodes per axis for ranks one to four.
Compare with $`2n+1`$ nodes on `some`, the union of up to 25 evenly
spaced draws and up to 25 with largest

```math
\mathrm{size}=\sum_{b,j}\|L_{b,j\cdot}\|^2\,\mathrm{mean}_i(Z_{b,ij}^2).
```

`change` is the largest absolute difference across those groups and draws.

## What must not change

* Integrate the product. The grouping and terms come from the call.
  These loadings are in predictor units even for Student errors.
* Retain row constants and the Jacobian. Both rules use the same centers
  and can miss a mode that no search finds even when `change` is small.

## Decisions

None recorded

## Checks

* Exact: `maths/checks/gaussian-scores.wl`
* Numerical: `tests/testthat/test-maths-gaussian.R`
