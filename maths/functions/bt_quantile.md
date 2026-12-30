<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Inverse conditional CDF

Supplies prior quantiles to [`bt_rng()`](bt_rng.md), displays and proposal widths.

| | |
| --- | --- |
| Function | `bt_quantile()` in [R/laws.R](../../R/laws.R) |
| Uses | `.correlation_forward()`, [`.law_context()`](dot-law_context.md), `.law_error()`, `.law_logadd()`, `.law_logdiff()`, `.law_tail()`, `.law_values()`, [`.mixture_quantile()`](dot-mixture_quantile.md) |
| Used by | [`.convolve_pair()`](dot-convolve_pair.md), `.hold_draws()`, [`.log_smoothed_density()`](dot-log_smoothed_density.md), [`.mixture_quantile()`](dot-mixture_quantile.md), `.multiplier_average()`, [`.ordered_affine_beta_prob()`](dot-ordered_affine_beta_prob.md), [`.ordered_dirichlet3_product_prob()`](dot-ordered_dirichlet3_product_prob.md), [`.ordered_eval_component()`](dot-ordered_eval_component.md), [`.ordered_inv_abs_moment()`](dot-ordered_inv_abs_moment.md), [`.ordered_irwin_hall_product_prob()`](dot-ordered_irwin_hall_product_prob.md), [`.ordered_scaled_beta_prob()`](dot-ordered_scaled_beta_prob.md), [`.ordered_smooth_t_prob()`](dot-ordered_smooth_t_prob.md), `.stratified_rng()`, [`bt_effect_probability()`](bt_effect_probability.md), [`bt_gate_mean()`](bt_gate_mean.md), `bt_law_range()`, [`bt_prepare_plot.bt_law()`](bt_prepare_plot.bt_law.md), [`bt_rng()`](bt_rng.md), [`bt_sampler_scale()`](bt_sampler_scale.md), [`bt_shape_ordinate()`](bt_shape_ordinate.md) |

## Model and estimand of a lower quantile

For $`0<p<1`$ return $`\inf\{x:P(X\le x)\ge p\}`$. At zero and one
return the effective lower and upper support bounds respectively.

## Derivation

**Step 1.** A point always gives its location. For a continuous law invert
[`bt_cdf()`](bt_cdf.md). With the notation of [`.law_context()`](dot-law_context.md) the required
base probabilities are

```math
F(q)=F(L)+pZ,\qquad S(q)=S(U)+(1-p)Z.
```

**Step 2.** `left` and `right` add those terms in logs. Pass the smaller log
probability and its side to the registry inverse. At a nonlocal
center the density vanishes, so return the location directly for
$`p=[1/2-F(L)]/Z`$ when the interval crosses it.

**Step 3.** Apply an increasing correlation map after inversion. For a mixture
solve the full CDF with [`.mixture_quantile()`](dot-mixture_quantile.md).

## What must not change

A finite overshoot is snapped to a bound only if both log tails agree
there within $`10^{-10}`$. Keep the leftmost solution across gaps.

## Decisions

None recorded

## Checks

`tests/testthat/test-laws.R`, `tests/testthat/test-nonlocal-laws.R`, `tests/testthat/test-maths-t1.R`
