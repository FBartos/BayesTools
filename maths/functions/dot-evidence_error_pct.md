<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Relative Monte Carlo error of a Bayes factor

Propagates paired probability errors and supplied ordinate diagnostics for `.test_ratio()`.

| | |
| --- | --- |
| Function | `.evidence_error_pct()` in [R/hypothesis.R](../../R/hypothesis.R) |
| Refers to | [`bt_mean_mcse()`](bt_mean_mcse.md) |
| Referred to by | [`.test_partition()`](dot-test_partition.md), [`bt_hypothesis()`](bt_hypothesis.md) |
| Name also occurs in | `.test_ratio()` |

## Model and estimand of evidence uncertainty

Estimate $`100\,\mathrm{SE}(\widehat{BF})/BF`$ to first order,
equivalently $`100\,\mathrm{SE}(\log\widehat{BF})`$. Regions
are measured on the same posterior chains. Simulated prior probabilities
come from a separate sample.

## Derivation

1. Differentiate the log ratio with respect to the component scores.
   `weights` are $`+1,-1`$ for two sides. For a mixture denominator
   the negative weights are $`-e^{s_j}/\sum_{k\ne i}e^{s_k}`$.
2. With event mask $`E_i`$ and indicator $`I_{ij}`$, write
   $`q_j=\overline{EI_j}/\bar E`$. Differentiating the log of
   this quotient yields the joint influence trace `score`.
   $`z_i=\frac{E_i}{\bar E}\sum_j w_j(I_{ij}/q_j-1)`$.
   Use zero off event. [`bt_mean_mcse()`](bt_mean_mcse.md) estimates the error of the
   mean of this trace with chain boundaries intact.
3. For simulated prior probabilities the binomial approximation to
   the log error is $`\sqrt{(1-p_j)/(n_jp_j)}`$. Sum these times
   $`|w_j|`$ as `prior_error` to allow unknown correlations. An integrated
   probability has its standard error relative to $`p_j`$ instead.
   Combine that term in quadrature with the posterior trace error.
4. Add the absolute-weighted `relative_mcse` of point ordinates
   without paired traces as a bound and multiply by 100.

## What must not change

Combine posterior indicators before estimating variance. Missing point diagnostics or a required zero posterior probability leave the error unavailable.

## Decisions

None recorded

## Checks

* `tests/testthat/test-hypothesis.R`
