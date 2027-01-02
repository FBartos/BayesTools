<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Inverse conditional CDF

Supplies prior quantiles to [`bt_rng()`](bt_rng.md), displays and proposal widths.

| | |
| --- | --- |
| Function | `bt_quantile()` in [R/laws.R](../../R/laws.R) |
| Refers to | [`.law_context()`](dot-law_context.md), [`.mixture_quantile()`](dot-mixture_quantile.md), [`bt_cdf()`](bt_cdf.md), [`bt_rng()`](bt_rng.md) |
| Referred to by | [`.mixture_quantile()`](dot-mixture_quantile.md), [`.moment_density()`](dot-moment_density.md), [`bt_gate_mean()`](bt_gate_mean.md), [`bt_rng()`](bt_rng.md), [`bt_sampler_scale()`](bt_sampler_scale.md), [`prior()`](prior.md) |
| Name also occurs in | `.budget_law_quantile()`, `.budget_share_density()`, `.constant_value()`, `.convolve_pair()`, `.derived_state()`, `.hold_draws()`, `.log_smoothed_density()`, `.log_spread()`, `.logit_quantile()`, `.mixture_quantile()`, `.multiplier_average()`, `.ordered_affine_beta_prob()`, `.ordered_dirichlet3_product_prob()`, `.ordered_eval_component()`, `.ordered_inv_abs_moment()`, `.ordered_irwin_hall_product_prob()`, `.ordered_scaled_beta_prob()`, `.ordered_smooth_t_prob()`, `.removed_density()`, `.removed_residual()`, `.share_log_density()`, `.stratified_rng()`, `.symmetric_law()`, `bt_effect_probability()`, `bt_gate_mean()`, `bt_law_range()`, `bt_prepare_plot.bt_law()`, `bt_rng()`, `bt_sampler_scale()`, `bt_shape_ordinate()`, `bt_total_budget_plan()` |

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

`tests/testthat/test-laws.R`, `tests/testthat/test-nonlocal-laws.R`, `tests/testthat/test-maths-laws.R`
