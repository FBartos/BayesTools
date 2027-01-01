<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Normalized Gaussian log likelihood

Evaluates the same density as the `dbtreduced` factor in [`bt_regression()`](bt_regression.md).

| | |
| --- | --- |
| Function | `bt_gaussian_loglik()` in [R/gaussian.R](../../R/gaussian.R) |
| Refers to | [`bt::reduced::reduce()`](bt__reduced__reduce.md), [`bt_gaussian()`](bt_gaussian.md), [`bt_regression()`](bt_regression.md) |
| Referred to by | [`bt::GaussianClusters::integrate()`](bt__GaussianClusters__integrate.md), [`bt::reduced::reduce()`](bt__reduced__reduce.md), [`bt_gaussian()`](bt_gaussian.md), [`bt_gaussian_effects()`](bt_gaussian_effects.md), [`bt_regression()`](bt_regression.md) |
| Name also occurs in | `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h` |

## Model and estimand of the marginal Gaussian density

For each draw, condition on $`\beta`$, $`s>0`$ and relative loadings
$`A`$. In `man/bt_gaussian.Rd`, $`z\sim N_K(0,I)`$ and
$`y\mid z\sim N_n(o+X\beta+sZA z,s^2 W^{-1})`$, with diagonal relative
precision $`W`$. Write $`\varphi_K`$ for the standard normal density.
The returned log density with respect to $`dy`$ is

```math
\ell=\log\int f(y\mid z)\varphi_K(z)\,dz=\log N_n(y\,;\,o+X\beta,s^2[W^{-1}+ZA A^\top Z^\top]).
```

## Derivation

**Step 1.** [`bt_gaussian()`](bt_gaussian.md) supplies $`r=W^{1/2}(y-o-X\beta)=u-Q\gamma`$
and $`U=W^{1/2}Z`$ through their products. `bt_gaussian_values()`
calls [`reduce()`](bt__reduced__reduce.md) for each row. Twice the negative joint exponent is

```math
\|r/s-UAz\|^2+\|z\|^2=\|r/s\|^2-2b^\top z+z^\top Mz,
```

where $`b=A^\top U^\top r/s`$ and $`M=I+A^\top U^\top UA`$.

**Step 2.** Write $`M=LL^\top`$. Changing variables to
$`t=L^\top z-L^{-1}b`$ leaves $`\|t\|^2`$ plus
$`D/s^2=\|r/s\|^2-\|L^{-1}b\|^2`$. The integral of
$`\exp(-\|t\|^2/2)`$ cancels the prior factor $`(2\pi)^{-K/2}`$.
The Jacobian is $`|L|^{-1}`$.

**Step 3.** `log_density()` evaluates `quadratic` $`D`$ from `state`, doubling
the off-diagonal entries and the linear term. With `log_weight`
$`=\log|W|`$ and `logdet` $`=2\log|L|`$, it returns

```math
\ell=-\tfrac12[D/s^2+\log|M|+n\log(2\pi)+2n\log s-\log|W|].
```

## What must not change

* Include every normalizer, even for equal weights. No degrees of freedom
  are spent on the fixed coefficients.
* Keep $`s`$ out of the factorization. A physical SD $`\tau`$ has
  loading $`\tau/s`$. Zero loadings require no inverse of $`A`$.

## Decisions

None recorded

## Checks

* Exact: `maths/checks/gaussian.wl`
* Numerical: `tests/testthat/test-maths-gaussian.R`
