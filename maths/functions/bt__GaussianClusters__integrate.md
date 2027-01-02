<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integrating one shared innovation per cluster

Transform the rows for [`gaussian_collapsed()`](bt__gaussian_collapsed.md) and save the conditional precision.

| | |
| --- | --- |
| Function | `bt::GaussianClusters::integrate()` in [src/gaussian_joint.h](../../src/gaussian_joint.h) |
| Refers to | [`bt::gaussian_collapsed()`](bt__gaussian_collapsed.md), [`bt_gaussian_effects()`](bt_gaussian_effects.md), [`bt_gaussian_loglik()`](bt_gaussian_loglik.md) |
| Referred to by | [`bt::GaussianAverage::integrate()`](bt__GaussianAverage__integrate.md), [`bt::GaussianAverage::restore()`](bt__GaussianAverage__restore.md), [`bt::gaussian_slope()`](bt__gaussian_slope.md) |
| Name also occurs in | `.convolve_pair()`, `bt_gate_mean()`, `selection_model()`, `src/bt_allocation_conv.h`, `src/bt_bridge_core.h`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/group_quadrature.h`, `src/joint_gates.h`, `src/latent_rows.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row_families.h`, `src/samplers.cpp` |

## Model and estimand of the cluster transformation

Given coefficients and scales, write $`r_i=y_i-o_i-X_i\beta=u_i e_g+\epsilon_i`$
for `owner` $`g`$, `loading` $`u_i`$, independent $`e_g\sim N(0,1)`$
and independent errors $`\epsilon_i\sim N(0,1/w_i)`$.
Return independent rows with the same marginal likelihood as
[`bt_gaussian_loglik()`](bt_gaussian_loglik.md) for this model. `restore()` draws the innovations
given the final coefficients as in [`bt_gaussian_effects()`](bt_gaussian_effects.md).

## Derivation

**Step 1.** Within each cluster start `information` $`h=1`$ and `score` $`b=0`$.
Before row $`i`$, the conditional law is $`N(b/h,1/h)`$.
Set $`a=\sqrt{w_i}u_i`$, $`h'=h+a^2`$, $`b'=b+w_i u_i r_i`$.

**Step 2.** The following rotation of the two standardized residuals has determinant
$`(h+a^2)/h'=1`$. It preserves their sum of squares.

```math
\frac{1}{\sqrt{h'}}\begin{pmatrix}\sqrt h&-a\\a&\sqrt h\end{pmatrix} \begin{pmatrix}\sqrt h(e_g-b/h)\\\sqrt{w_i}(r_i-u_i e_g)\end{pmatrix} =\begin{pmatrix}\sqrt{h'}(e_g-b'/h')\\\sqrt{w_i h/h'}(r_i-u_i b/h)\end{pmatrix}.
```

**Step 3.** Integrating the first normal leaves `precision` $`p_i=w_i h/h'`$
and residual $`t_i=r_i-u_i b/h`$. The unscaled row map is unit
triangular. Its density on the original rows is

```math
(2\pi)^{-n/2}\prod_i\sqrt{p_i}\,\exp(-\tfrac12\sum_i p_i t_i^2), \qquad \prod_i p_i=\prod_i w_i/\prod_g h_{g,\mathrm{final}}.
```

**Step 4.** `transform()` applies this linear map separately to $`y-o`$, `X` and
any slope using `gain` $`u_i/h`$. On the original rows `restore()`
recomputes the final score and draws $`b/h+\xi/\sqrt h`$, $`\xi\sim N(0,1)`$.

## What must not change

Accumulate scores from the input rows. Keep the precision determinant
when scales or loadings change.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-gaussian-joint.R` and `maths/checks/gaussian-joint.wl`.
