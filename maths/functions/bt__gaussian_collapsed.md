<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian likelihood conditional on the gates

Integrate the location coefficients in scaled prior coordinates.

| | |
| --- | --- |
| Function | `bt::gaussian_collapsed()` in [src/gaussian_joint.h](../../src/gaussian_joint.h) |
| Refers to | [`.configuration_laws()`](dot-configuration_laws.md) |
| Referred to by | [`bt::GaussianClusters::integrate()`](bt__GaussianClusters__integrate.md), [`bt::Kernel::fit_working_chart()`](bt__Kernel__fit_working_chart.md), [`bt::Kernel::gaussian()`](bt__Kernel__gaussian.md), [`bt::gaussian_joint_update()`](bt__gaussian_joint_update.md), [`bt::gaussian_slope()`](bt__gaussian_slope.md) |
| Name also occurs in | `src/gaussian_joint.h`, `src/samplers.cpp` |

## Model and estimand of the collapsed log likelihood

Fix the gates and scales. Restrict `X`, `mean` $`m`$ and the diagonal
matrix $`D`$ of prior SDs to `active` columns. For diagonal `precision`
$`W`$, offset $`o`$, $`\beta\sim N(m,D^2)`$ and
$`y\mid\beta\sim N(o+X\beta,W^{-1})`$, return
$`\log p(y\mid G,\mathrm{scales})+n\log(2\pi)/2`$.
This is the likelihood part of [`.configuration_laws()`](dot-configuration_laws.md). Closed slabs
integrate to one.

## Derivation

**Step 1.** `gaussian_detail::prepare()` forms $`A=W^{1/2}XD`$, `inverse` $`1/h_j`$ with
$`h_j=\sqrt{1+A_j^\top A_j}`$, and `columns` $`B=AH^{-1}`$
for $`H=\mathrm{diag}(h)`$. In $`\beta=m+DH^{-1}v`$, the Jacobian
$`|D|/|H|`$ leaves prior density
$`(2\pi)^{-k/2}|H|^{-1}\exp(-\|H^{-1}v\|^2/2)`$ for $`k`$ active columns.

**Step 2.** `gaussian_detail::condition()` subtracts their `shift` from `centered` to get
$`r=W^{1/2}(y-o-Xm)`$. The unit-diagonal `gram` has lower factor
`lower` $`F`$. Two triangular solves give `mode` $`\hat v`$ from

```math
FF^\top=H^{-2}+B^\top B,\qquad FF^\top\hat v=B^\top r.
```

**Step 3.** The joint quadratic splits into
$`\|F^\top(v-\hat v)\|^2+\|r-B\hat v\|^2+\|H^{-1}\hat v\|^2`$.
The integral of the first exponential is $`(2\pi)^{k/2}/|F|`$.
Thus `residual` is $`e=r-B\hat v`$, `penalty` is
$`P=\sum_j\log(h_j F_{jj})+\|H^{-1}\hat v\|^2/2`$, and `result` is

```math
\ell=\tfrac12\sum_i\log W_{ii}-P-\tfrac12 e^\top e.
```

## What must not change

Keep the precision term for changing scales, e.g. $`W_{ii}=1/(v_i+\tau^2)`$
for known variances $`v_i`$. Evaluate residuals directly to avoid
subtracting large fitted and total sums of squares. Add priors separately.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R`, `tests/testthat/test-maths-gaussian-joint.R`
and `maths/checks/gaussian-joint.wl`.
