<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Retained probability of a truncated law

Provides the common normalizer for density, tails and inversion.

| | |
| --- | --- |
| Function | `.law_context()` in [R/laws.R](../../R/laws.R) |
| Refers to | [`prior()`](prior.md) |
| Referred to by | [`bt_cdf()`](bt_cdf.md), [`bt_quantile()`](bt_quantile.md) |
| Name also occurs in | `.beta_logit_code()`, `.bridge_binding()`, `.bridge_estimate()`, `.bridge_product_estimate()`, `.bridge_state_binding()`, `.bt_law_poles()`, `.convolve_pair()`, `.correlation_law()`, `.law_log_tails()`, `.ordered_affine_beta_prob()`, `.ordered_dirichlet3_product_prob()`, `.ordered_eval_component()`, `.ordered_inv_abs_moment()`, `.ordered_irwin_hall_product_prob()`, `.ordered_law_zero_asymp()`, `.ordered_scaled_beta_prob()`, `.probability_law()`, `.share_factor()`, `.single_law_probability()`, `bt_cdf()`, `bt_law_end_asymp()`, `bt_law_jags()`, `bt_law_probability()`, `bt_log_density()`, `bt_mixture()`, `bt_quantile()`, `bt_rng()`, `bt_tail_index()`, `bt_total_budget()`, `prior()`, `prior_g()`, `prior_ordered()`, `prior_regularized()` |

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

`tests/testthat/test-laws.R`, `tests/testthat/test-maths-laws.R`
