<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integrated likelihood of one group

Each draw supplies one score for leave-one-group-out analysis.

| | |
| --- | --- |
| Function | `bt::reduced::GroupQuadrature::integrate()` in [src/group_quadrature.h](../../src/group_quadrature.h) |
| Refers to | [`bt::reduced::row_log_likelihood()`](bt__reduced__row_log_likelihood.md), [`bt::reduced::row_slopes()`](bt__reduced__row_slopes.md), [`bt_group_loglik()`](bt_group_loglik.md) |
| Referred to by | [`bt::reduced::row_log_likelihood()`](bt__reduced__row_log_likelihood.md) |
| Name also occurs in | `.convolve_pair()`, `bt_gate_mean()`, `selection_model()`, `src/bt_allocation_conv.h`, `src/bt_bridge_core.h`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/group_quadrature.h`, `src/joint_gates.h`, `src/latent_rows.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row_families.h`, `src/samplers.cpp` |

## Model and estimand of the group log likelihood

At fixed shape and scale, [`bt_group_loglik()`](bt_group_loglik.md) copies `linear` into `eta_`,
including offsets and effects held fixed. Concatenate the supplied
products $`Z_b L_b`$ into $`F`$ in predictor units. Multiply
relative Student loadings by the residual scale before calling.
For normalized row laws $`f_i`$, integrate one shared standard
normal vector $`z`$ over all rows of the group.

```math
L=\log\int\varphi_q(z)\prod_{i\in g} f_i(y_i\mid\eta_i+F_i z)\,dz.
```

## Derivation

**Step 1.** `compress` orthogonalizes the rows of `F_` twice. If $`F=BQ`$
with orthonormal rows of $`Q`$, then $`Qz\sim N(0,I_r)`$ and
$`BB^\top=FF^\top`$. Keep $`B`$ as the new `F_`. Squared
residuals at most $`10^{-20}`$ times the largest squared row
norm are treated as zero. Rank zero needs just the conditional score.

**Step 2.** Sum `row_constant` and `row_shape` into $`D`$. With the remaining
kernels $`\ell_i`$ from [`row_log_likelihood()`](bt__reduced__row_log_likelihood.md), `height()` and `slopes()` compute

```math
h(z)=-z^\top z/2+\sum_i\ell_i(\eta_i+F_i z),\quad g=F^\top\ell'-z,\quad H=I+F^\top\mathrm{diag}(w)F.
```

[`bt::reduced::row_slopes()`](bt__reduced__row_slopes.md) supplies $`w=-\ell''`$ for discrete
rows. For Student errors with residual $`e`$, scale $`s`$ and
degrees of freedom $`a`$, the score is $`we`$ where
$`w=(a+1)/(as^2+e^2)`$. Use this positive conditional mean
precision in place of observed curvature, which can be negative.

**Step 3.** Starting at zero, `find_mode` solves $`H\Delta=g`$, halving
steps until height does not fall. The last center is $`b`$.
For Student data $`h`$ can have several modes. $`\ell_i`$ is
concave only for $`|e_i|<s\sqrt{a}`$. `centers` starts another
search from every center $`b_k`$ found and every row, at the point
closest to $`b_k`$ that gives the row a zero residual $`e_i`$:

```math
b_k+\frac{Mf_ie_i}{f_i^\top Mf_i},\qquad M\in\{I,H_k^{-1}\}
```

with $`f_i`$ the loadings of the row. The metric $`H_k`$ keeps rows
that $`b_k`$ explains in other directions in place, so that the
searches reach combinations of the solutions of different effects,
also of correlated predictors. It leaves out a
start whose predictors are all within $`s\sqrt{a}/2`$ of an earlier
start or its center, ends a search that comes as close to a known
center, does not continue from a center with
$`m_k`$ of step 5 below $`e^{-20}`$ of the largest, and drops
those below $`e^{-16}`$. A center is a stationary point, which can
be a saddle point between two maxima.
`factor` stores the lower factor
$`H=AA^\top`$. Set `C_` $`=A^{-\top}`$ by back substitution.

**Step 4.** Substitute $`z=b+Ct`$. The Jacobian is
$`|\det C|=\prod_j A_{jj}^{-1}`$. Dividing by the standard
normal density of $`t`$ cancels $`(2\pi)^{-r/2}`$. With
tensor nodes $`t`$ and products of normal weights $`W_t`$,

```math
L_m=D-\sum_j\log A_{jj}+\log\sum_t W_t\exp[h(b+Ct)+t^\top t/2].
```

`sum_rule` uses `G_` $`=FC`$ (divided by scale for Student),
factors exponentials across axes and multiplies terms with equal
powers before taking logs. `top` scales the sum. The fallback
evaluates the same expression directly with `height`.

**Step 5.** With several centers $`b_k`$, let $`q_k`$ be the normal density
with mean $`b_k`$ and covariance $`C_kC_k^\top`$, and
$`m_k=|\det C_k|\exp[h(b_k)]`$. For every $`z`$

```math
e^{h(z)}=\sum_k m_kq_k(z)\,\frac{e^{h(z)}}{\sum_j m_jq_j(z)}.
```

`divide` integrates each part with the rule of its own $`q_k`$.
One center gives step 4. The identity holds for any choice of
centers, but the error of the finite rules depends on them.

**Step 6.** The rule integrates polynomials through degree $`2m-1`$ per
axis under standard normal weight. The remaining integrand is
generally nonpolynomial. For ranks one to four [`bt_group_loglik()`](bt_group_loglik.md)
uses $`m=15,11,7,5`$, respectively. It reports the maximum
$`|L_{2m+1}-L_m|`$ over groups and the union of up to 25 evenly
spaced draws and up to 25 with largest loading score
$`\sum_{b,j}\mathrm{mean}_i(Z_{bij}^2)\sum_k L_{bjk}^2`$
for term factors $`L_b`$. The sets can overlap. Higher ranks are refused.

## What must not change

Keep the joint product inside the integral. The refinement measures
change only. Both rules use the same centers and can miss mass at a mode
that no search finds.

## Decisions

None recorded

## Checks

* `tests/testthat/test-group-loglik.R`
* `tests/testthat/test-maths-likelihood-kernels.R`
* `maths/checks/row-identities.wl`
