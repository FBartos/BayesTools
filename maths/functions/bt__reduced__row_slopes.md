<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Score and observed information of discrete rows

Used by the adaptive group rule and the quadratic proposal.

| | |
| --- | --- |
| Function | `bt::reduced::row_slopes()` in [src/latent_rows.h](../../src/latent_rows.h) |
| Refers to | [`bt::reduced::row_log_likelihood()`](bt__reduced__row_log_likelihood.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md) |
| Referred to by | [`bt::reduced::GroupQuadrature::integrate()`](bt__reduced__GroupQuadrature__integrate.md) |
| Name also occurs in | `src/gaussian-nodes.cpp`, `src/group_quadrature.h`, `src/latent_rows.h` |

## Model and estimand of the slope and curvature

For the binomial and count laws of [`bt_latent_gaussian()`](bt_latent_gaussian.md), return
$`(\ell'(x),-\ell''(x))`$ conditional on shape. `row_maximum`
supplies $`\sup_x\ell(x)`$ on the scale of [`bt::reduced::row_log_likelihood()`](bt__reduced__row_log_likelihood.md).

## Derivation

**Step 1.** Logistic and negative binomial kernels have form
$`yz-b\log(1+e^z)`$ with $`(z,b)=(x,n)`$ or
$`(x-\log a,y+a)`$. Since $`p'=p(1-p)`$ for logistic
$`p`$, return $`(y-bp,bp(1-p))`$. For logit,
$`2p-1=\tanh(x/2)`$.

**Step 2.** Probit uses `up` $`u=\varphi(x)/\Phi(x)`$ and `down`
$`d=\varphi(x)/\Phi(-x)`$. Differentiating those ratios gives

```math
(yu-(n-y)d,\quad yu(u+x)+(n-y)d(d-x)).
```

**Step 3.** For either binomial link or the negative binomial odds, the
optimum has probability $`y/b`$ with $`b=n`$ for probit.
With `rest` $`r=b-y`$, the supremum is
$`-y\log(1+r/y)-r\log(1+y/r)`$, taking zero terms by limits.

**Step 4.** Differentiating $`yx-e^x`$ gives $`(y-e^x,e^x)`$ and
supremum $`y\log y-y`$, zero at zero counts.

## What must not change

The second component is minus the second derivative. Student rows use
a separate working curvature for group integration.

## Decisions

None recorded

## Checks

* `tests/testthat/test-latent-rows.R`
* `tests/testthat/test-group-loglik.R`
