<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Product integral near zero for a total separated from zero

[`.ordered_eval_component()`](dot-ordered_eval_component.md) uses this rule between knots of the share law.

| | |
| --- | --- |
| Function | `.ordered_smooth_t_prob()` in [R/ordered-simplex.R](../../R/ordered-simplex.R) |
| Uses | `.beta_quad_nodes()`, `.exact_sum_prods()`, `.irwin_hall_cdf()`, [`.irwin_hall_density()`](dot-irwin_hall_density.md), `.ordered_gl_rule()`, [`bt_cdf()`](bt_cdf.md), [`bt_quantile()`](bt_quantile.md) |
| Used by | [`.ordered_eval_component()`](dot-ordered_eval_component.md) |

## Model and estimand of the interior product

Let $`L=b+TS`$ for a fixed offset, a continuous total independent of
the Dirichlet projection $`S=c^\top W`$, and $`|T|\ge d>0`$.
The weights straddle zero with no zero knot. For $`y=x-b`$ with
$`|y|<0.9d\min_j|c_j|`$, find the density and strict tails at $`x`$.

## Derivation

**Step 1.** Condition on $`T=t`$. Set $`u=F_T(t)`$ so $`du=f_T(t)dt`$.
With $`t(u)=F_T^{-1}(u)`$ the density is

```math
f_L(x)=\int_0^1 f_S(y/t(u))\,\frac{du}{|t(u)|}.
```

The lower tail integrates $`F_S(y/t(u))`$ for positive totals
and its complement for negative totals. Reverse for the upper tail.

**Step 2.** `eval_w` uses the affine Beta or uniform-sum law of
[`.ordered_simplex_nodes()`](dot-ordered_simplex_nodes.md), dividing densities by the span or step.
For three general values let $`P`$ be the mass on positive weights.
By gamma aggregation, $`P\sim\mathrm{Beta}(A_+,A_-)`$ independently
of the within-sign fractions. The side with two weights has upper
fraction `nz$u` with the corresponding two Beta shapes, upper first.
Write `s_pos` and `s_neg` for absolute within-sign averages. Then

```math
S=P(s_++s_-)-s_-,\qquad f_S(w)=E\left[\frac{f_P((w+s_-)/(s_++s_-))}{s_++s_-}\right].
```

Average the two Beta tails at the same argument without the divisor.

**Step 3.** Integrate with 32-point rules on `u_pts`, splitting also at a Laplace
location and geometric distances from zero when needed. `inv_abs_t`
supplies the density Jacobian.

## What must not change

The interior condition keeps every `w_vec` between the knots around zero.
Keep the sign reversal even though the density uses an absolute value.

## Decisions

None recorded

## Checks

`tests/testthat/test-ordinates.R`.
