<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Gaussian coordinates for transporting location coefficients

Build the open-state map used by [`Kernel::finite()`](bt__Kernel__finite.md) and [`Kernel::joint_branch_gate()`](bt__Kernel__joint_branch_gate.md).

| | |
| --- | --- |
| Function | `bt::Kernel::fit_working_chart()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::Kernel::finite()`](bt__Kernel__finite.md), [`bt::Kernel::joint_branch_gate()`](bt__Kernel__joint_branch_gate.md), [`bt::gaussian_collapsed()`](bt__gaussian_collapsed.md) |
| Referred to by | [`bt::GaussianWhitening::apply()`](bt__GaussianWhitening__apply.md), [`bt::Kernel::finite()`](bt__Kernel__finite.md), [`bt::Kernel::joint_branch_gate()`](bt__Kernel__joint_branch_gate.md) |
| Name also occurs in | `src/gaussian_joint.h`, `src/samplers.cpp` |

## Model and estimand of the working regression

Given the other coordinates, take a working Gaussian regression of
`wc.y` on `wc.X` with offset `offset_in`, residual covariance $`V`$
and optional standard normal cluster effects. Write $`m,s`$ for slab
means and SDs. Match prior and working posterior standard normal
coordinates while keeping the fitted graph density in the state odds.

## Derivation

**Step 1.** Use weighted scalar precisions or whiten residuals and design by the
fixed or dynamic block Cholesky factors. For `kBlockEig2` rotate by
$`Q^\top`$ and scale by $`D^{-1/2}`$ with
$`D_{ii}=\lambda_i+a`$. The remaining covariance is
$`I+bvv^\top`$, with `ut` $`v=D^{-1/2}u`$. Its inverse square
root is $`I-\alpha vv^\top`$, where
$`\alpha=b/[r(1+r)]`$, $`r=\sqrt{1+b v^\top v}`$. This acts
by $`1/r`$ along $`v`$ and by one on its orthogonal complement.

**Step 2.** Whiten any loadings with the rows. For each cluster save `info`
$`1+l^\top P l`$ for pre-integration precision $`P`$. Integrate
the innovation before computing the working regression with
[`gaussian_collapsed()`](bt__gaussian_collapsed.md)'s scaled normal equations.

**Step 3.** Write $`S=\mathrm{diag}(s)`$, $`D_*=\mathrm{diag}(\mathrm{scale})`$.
In coordinates $`D_*^{-1}(\beta-m)`$ the posterior has `mode`
$`v_*`$ and precision $`LL^\top`$ (`lower`). For shared $`u`$,

```math
\beta_0=m+Su,\qquad \beta_1=m+D_*(v_*+L^{-\top}u).
```

**Step 4.** Invert the open map by multiplying its centered coordinates by
$`L^\top`$. Since `w.log_scale` is $`\log(s_j/D_{*,jj})`$,
`out.log_jac` is the relative log determinant

```math
\log|\partial\beta_1/\partial\beta_0|=-\sum_j(\mathrm{log\_scale}_j+\log L_{jj}).
```

## What must not change

Use the original slab units and the transpose solve. The offset must
exclude the terms being transported in both directions.

## Decisions

None recorded

## Checks

* `tests/testthat/test-cpp20-abi-codec.R`
* `RoBMA/tests/testthat/test-sampler-ownership.R`
* `RoBMA/tests/testthat/test-selection-exchange.R`
* `maths/checks/sampler-maps.py`
