<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Product integral for equally spaced weights

Used by [`.ordered_eval_component()`](dot-ordered_eval_component.md) with a flat allocation.

| | |
| --- | --- |
| Function | `.ordered_irwin_hall_product_prob()` in [R/ordered-simplex.R](../../R/ordered-simplex.R) |
| Uses | `.conv_end_asymp()`, `.exact_sum_prods()`, `.irwin_hall_cdf()`, [`.irwin_hall_density()`](dot-irwin_hall_density.md), `.irwin_hall_nodes()`, [`.law_context()`](dot-law_context.md), `.law_log_density()`, `.ordered_active_s_intervals()`, `.ordered_gl_rule()`, [`.ordered_inv_abs_moment()`](dot-ordered_inv_abs_moment.md), [`.ordered_law_zero_asymp()`](dot-ordered_law_zero_asymp.md), [`.ordered_product_s_density()`](dot-ordered_product_s_density.md), [`.ordered_zero_density_onesign()`](dot-ordered_zero_density_onesign.md), [`bt_law_probability()`](bt_law_probability.md), [`bt_quantile()`](bt_quantile.md) |
| Used by | [`.ordered_eval_component()`](dot-ordered_eval_component.md) |

## Model and estimand of the uniform-sum product

For an independent continuous total $`T`$ and $`n+1`$ flat Dirichlet
shares with weights $`v_1,v_1+h,\ldots,v_1+nh`$, $`h>0`$, find the
density and strict tails of $`L=b+TS`$ at $`x`$, where $`S`$ is the
weighted share sum and $`b`$ is fixed.

## Derivation

**Step 1.** By [`.ordered_simplex_nodes()`](dot-ordered_simplex_nodes.md), $`S=v_1+hX`$ for an Irwin-Hall
variate of order $`n`$. Thus `ih_fs` is $`f_X((s-v_1)/h)/h`$.
For `y_raw` $`y=x-b\ne0`$ use [`.ordered_product_s_density()`](dot-ordered_product_s_density.md) on
the active intervals and the conditional tails on the whole support.
Split at the integer images `knots`, at $`y/t`$ for total quantiles,
kinks and bounds, and at zero for sign changes. Interior panels use
24-point rules and singular total ends use 32 points.

**Step 2.** At zero, a fixed sign of $`S`$ selects the corresponding tails of
$`T`$. Use [`.ordered_zero_density_onesign()`](dot-ordered_zero_density_onesign.md). If a terminal weight
is zero, the mass on the others is $`U\sim\mathrm{Beta}(n,1)`$.
After reflection if needed, their normalized projection is
$`h(1+X_{n-1})`$, with $`X_0=0`$. Integrate its reciprocal.

**Step 3.** For a crossing, opposite signs give the lower tail by independence.
Since $`f_S(0)>0`$, conditioning on the total gives

```math
f_L(b)=f_S(0)E[1/|T|].
```

This diverges if either active side of the total has order at most one.
Otherwise sum the two [`.ordered_inv_abs_moment()`](dot-ordered_inv_abs_moment.md) integrals.

## What must not change

Integrate tails outside the density intervals too. The scale factor
$`1/h`$ belongs only to the density of the projection.

## Decisions

None recorded

## Checks

`tests/testthat/test-ordinates.R` and `tests/testthat/test-maths-t9.R`.
