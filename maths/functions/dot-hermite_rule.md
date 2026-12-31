<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Standard normal quadrature

Builds the one-dimensional rule used in every axis of [`bt_group_loglik()`](bt_group_loglik.md).

| | |
| --- | --- |
| Function | `.hermite_rule()` in [R/gaussian.R](../../R/gaussian.R) |
| Refers to | [`bt_group_loglik()`](bt_group_loglik.md) |
| Referred to by | [`bt_group_loglik()`](bt_group_loglik.md) |
| Name also occurs in | `bt_group_loglik()` |

## Model and estimand of the Hermite rule

For $`Z\sim N(0,1)`$, approximate $`\mathrm{E}[f(Z)]`$ by
$`\sum_i w_i f(x_i)`$. The Gauss-Hermite rule of `man/bt_group_loglik.Rd`
integrates every polynomial of degree at most $`2n-1`$ exactly.

## Derivation

**Step 1.** With $`h_{-1}=0,h_0=1`$, the standard normal orthonormal polynomials obey

```math
\sqrt{j}h_j(x)=xh_{j-1}(x)-\sqrt{j-1}h_{j-2}(x).
```

Hence at a root of $`h_n`$, the vector of the first $`n`$
polynomials is an eigenvector of `J` with eigenvalue `x`.

**Step 2.** Its squared norm `total` accumulates `h` squared. Orthogonality
of the normalized eigenvectors gives

```math
w_i=1/\sum_{j=0}^{n-1}h_j(x_i)^2,\qquad \sum_i w_i h_j(x_i)=\mathbf{1}_{j=0}\quad (0\le j<n).
```

**Step 3.** Divide the polynomial by $`h_n`$. The multiple integrates to zero
by orthogonality and vanishes at every node. Step 2 integrates the remainder.

## What must not change

* The weights sum to one. The nodes already have the standard normal scale.

## Decisions

None recorded

## Checks

* Exact: `maths/checks/gaussian-scores.wl`
* Numerical: `tests/testthat/test-maths-gaussian.R`
