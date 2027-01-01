<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint conditional draws of Gaussian innovations

Completes posterior draws from [`bt_gaussian()`](bt_gaussian.md). The latent model uses
the same conditional draw given its current row statistics.

| | |
| --- | --- |
| Function | `bt_gaussian_effects()` in [R/gaussian.R](../../R/gaussian.R) |
| Refers to | [`bt_gaussian()`](bt_gaussian.md), [`bt_gaussian_loglik()`](bt_gaussian_loglik.md) |
| Referred to by | [`bt::GaussianClusters::integrate()`](bt__GaussianClusters__integrate.md), [`bt_gaussian()`](bt_gaussian.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md), [`bt_regression()`](bt_regression.md) |
| Name also occurs in | `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h` |

## Model and estimand of the group innovations

Under `man/bt_gaussian.Rd`, $`z\sim N_K(0,I)`$ and
$`y\mid z\sim N_n(o+X\beta+sZA z,s^2W^{-1})`$. The output is one
draw per parameter row from

```math
p(z\mid y,\beta,s,A)=\frac{\varphi_K(z) f(y\mid z,\beta,s,A)}{\int\varphi_K(t) f(y\mid t,\beta,s,A)\,dt}.
```

Physical group coefficients are $`sAz`$.

## Derivation

**Step 1.** As in [`bt_gaussian_loglik()`](bt_gaussian_loglik.md), the conditional precision is
$`M=I+A^\top S A=LL^\top`$, with $`S=Z^\top W Z`$.
In `draw_effects()`, `score` equals $`Z^\top W(y-o-X\beta)/s`$
from the first column of `T` minus the others times `gamma`, divided
by `sd`. `project_loadings()` gives $`b=A^\top\mathrm{score}`$.

**Step 2.** Completing the square gives the density

```math
|L|(2\pi)^{-K/2}\exp[-\|L^\top z-L^{-1}b\|^2/2].
```

`solve_forward()` stores $`L^{-1}b`$ in `rhs`. Add independent
$`\epsilon\sim N_K(0,I)`$ and apply `solve_backward()` to obtain

```math
z=L^{-\top}(L^{-1}b+\epsilon)\sim N_K(M^{-1}b,M^{-1}).
```

**Step 3.** `origin` restores the original order before R transposes `values`
and names each column. Multiplying this conditional law by the
marginal parameter posterior gives the full joint posterior.

## What must not change

* Draw all terms together. Crossed effects can be dependent given the data.
* Keep the innovation even when its loading vanishes. An unused innovation
  retains its standard normal law.

## Decisions

None recorded

## Checks

* Exact: `maths/checks/gaussian.wl`
* Numerical: `tests/testthat/test-maths-gaussian.R`
