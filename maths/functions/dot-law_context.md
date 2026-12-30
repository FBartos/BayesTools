<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Retained probability of a truncated law

Provides the common normalizer for density, tails and inversion.

| | |
| --- | --- |
| Function | `.law_context()` in [R/laws.R](../../R/laws.R) |
| Uses | `.improper_error()`, `.law_contrast()`, `.law_error()`, `.law_logdiff()`, `.law_parameters()`, `.law_scalar()`, `.law_tail()` |
| Used by | [`.beta_logit_code()`](dot-beta_logit_code.md), `.bridge_binding()`, `.bridge_estimate()`, [`.bridge_product_estimate()`](dot-bridge_product_estimate.md), [`.bridge_state_binding()`](dot-bridge_state_binding.md), `.bt_law_poles()`, [`.convolve_pair()`](dot-convolve_pair.md), [`.correlation_law()`](dot-correlation_law.md), `.law_log_tails()`, [`.ordered_affine_beta_prob()`](dot-ordered_affine_beta_prob.md), [`.ordered_dirichlet3_product_prob()`](dot-ordered_dirichlet3_product_prob.md), [`.ordered_eval_component()`](dot-ordered_eval_component.md), [`.ordered_inv_abs_moment()`](dot-ordered_inv_abs_moment.md), [`.ordered_irwin_hall_product_prob()`](dot-ordered_irwin_hall_product_prob.md), [`.ordered_law_zero_asymp()`](dot-ordered_law_zero_asymp.md), [`.ordered_scaled_beta_prob()`](dot-ordered_scaled_beta_prob.md), `.probability_law()`, `.share_factor()`, `.single_law_probability()`, [`bt_cdf()`](bt_cdf.md), [`bt_law_end_asymp()`](bt_law_end_asymp.md), [`bt_law_jags()`](bt_law_jags.md), [`bt_law_probability()`](bt_law_probability.md), [`bt_log_density()`](bt_log_density.md), [`bt_mixture()`](bt_mixture.md), [`bt_quantile()`](bt_quantile.md), [`bt_rng()`](bt_rng.md), [`bt_tail_index()`](bt_tail_index.md), [`prior()`](prior.md), [`prior_g()`](prior_g.md), [`prior_ordered()`](prior_ordered.md), [`prior_regularized()`](prior_regularized.md) |

## Model and estimand of the truncation constant

For a continuous base law in [`prior()`](prior.md) write $`S=1-F`$.
The conditional probability of an event is its mass inside
$`[L,U]`$ divided by $`Z=P(L\le X_0\le U)`$.

## Derivation

**Step 1.** `left` and `right` store $`\log F(L)`$ and $`\log S(U)`$.
At natural bounds the excluded probabilities are zero.

**Step 2.** If $`F(L)>1/2`$, `start` is $`\log S(L)`$ and `log_mass` is
$`\log[S(L)-S(U)]`$. Otherwise take $`\log[F(U)-F(L)]`$.
Factoring out the larger probability gives `.law_logdiff()`

```math
\log(e^a-e^b)=a+\log[-\mathrm{expm1}(b-a)],\qquad a\ge b.
```

**Step 3.** A retained point has unit mass. Improper kernels keep their arbitrary
constant. A mapped correlation inherits the normalized base context.

## What must not change

Reject an empty support or continuous retained mass below $`10^{-8}`$.
The support is in the units of the reported parameter.

## Decisions

None recorded

## Checks

`tests/testthat/test-laws.R`, `tests/testthat/test-maths-t1.R`
