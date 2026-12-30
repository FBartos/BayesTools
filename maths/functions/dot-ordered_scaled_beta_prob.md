<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# A total multiplied by an allocation subset

[`.ordered_eval_component()`](dot-ordered_eval_component.md) uses this integral when all nonzero
increment weights are equal.

| | |
| --- | --- |
| Function | `.ordered_scaled_beta_prob()` in [R/ordered-beta.R](../../R/ordered-beta.R) |
| Uses | `.beta_quad_nodes()`, `.conv_end_asymp()`, `.exact_sum_prods()`, [`.law_context()`](dot-law_context.md), `.law_log_density()`, `.model_stop()`, `.ordered_gl_rule()`, [`.ordered_inv_abs_moment()`](dot-ordered_inv_abs_moment.md), [`.ordered_law_zero_asymp()`](dot-ordered_law_zero_asymp.md), [`bt_law_probability()`](bt_law_probability.md), [`bt_quantile()`](bt_quantile.md) |
| Used by | [`.ordered_dirichlet3_product_prob()`](dot-ordered_dirichlet3_product_prob.md), [`.ordered_eval_component()`](dot-ordered_eval_component.md) |

## Model and estimand of a scaled Beta product

Let $`L=b+aTU`$, where $`b`$ is fixed, $`a\ne0`$ and the
continuous total $`T`$ is independent of the mass $`U`$ on nonzero
weights. Aggregating Dirichlet concentrations gives
$`U\sim\mathrm{Beta}(A,B)`$. Find the continuous density and both
strict tails at $`x`$.

## Derivation

**Step 1.** Set `y_raw` to $`x-b`$ using the offset dot product, then
$`y=(x-b)/a`$. For $`y\ne0`$ the conditional transformation
$`t=y/u`$ gives

```math
f_L(x)=\int_{u_{\rm lo}}^{u_{\rm hi}}\frac{f_T(y/u)}{|a|u}\frac{u^{A-1}(1-u)^{B-1}}{B(A,B)}\,du.
```

Intersect $`0<u<1`$ with $`t_{\rm lo}\le y/u\le t_{\rm hi}`$.
For positive $`y`$, start at $`y/t_{\rm hi}`$ if the upper
bound is positive and stop at $`y/t_{\rm lo}`$ if the lower
bound is positive. Reflect both $`y,T`$ for negative $`y`$.

**Step 2.** For positive $`a`$, integrate $`F_T(y/u)`$ for the lower tail
and its complement for the upper tail. Swap for negative $`a`$.
`mass_lo` and `mass_hi` add the Beta masses outside the active
interval to the tails whose conditional probability there is one.
`.beta_quad_nodes()` splits at images of total quantiles.

**Step 3.** At a singular total end $`e`$, change from $`u`$ to $`t`$
using $`|du|/u=|dt|/|t|`$. Write $`f_T(t)\sim C|t-e|^{q-1}`$.
`eval_t_end_panel` sets $`|t-e|=\Delta z^{1/p}`$, with Jacobian
$`\Delta z^{1/p-1}/p`$. Use $`p=q`$, or $`p=B+q-1`$ if
$`u=1`$ coincides with an inner total boundary, since
$`1-u=|t-e|/|t|`$ there. A nonpositive combined order diverges.

**Step 4.** Near a nonzero outer end $`e`$ put `delta_e`
$`\delta=|ae-(x-b)|/|ae|`$ and $`u=1-\delta w`$.
Then $`|du|=\delta\,dw`$ and
$`|y/u-e|=|e|\delta(1-w)/u`$. `eval_w_half` removes singular
powers by integrating in $`w^B`$ or $`(1-w)^q`$. For small
distances $`d`$ the end tail is $`Cd^q/q`$. Integrating the
leading density in $`w`$ gives

```math
f_L(x)\sim\frac{C B(B,q)|e|^{q-1}}{|a|B(A,B)}\delta^{B+q-1}.
```

At the boundary this is infinite, finite or zero as $`B+q`$
is below, equal to or above one.

**Step 5.** At `y_raw` zero use the sign of $`aT`$ for tails and the cases
of [`.ordered_zero_density_onesign()`](dot-ordered_zero_density_onesign.md) with $`H=|a|`$ for density.

## What must not change

Keep the absolute scale Jacobian and distinguish a shrinking outer
interval from an inner singularity at the same Beta endpoint.

## Decisions

None recorded

## Checks

`maths/checks/ordered-contrast.wl`, `tests/testthat/test-maths-t9.R`
and `tests/testthat/test-ordinates.R`.
