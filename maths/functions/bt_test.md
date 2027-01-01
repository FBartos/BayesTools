<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Point and directional tests of Gaussian contrasts

Compares the contrast prior with the corresponding fitted draws.

| | |
| --- | --- |
| Function | `bt_test()` in [R/linear.R](../../R/linear.R) |
| Refers to | [`bt_density_ratio()`](bt_density_ratio.md), [`bt_draws_log_density()`](bt_draws_log_density.md), [`bt_linear_law()`](bt_linear_law.md), [`bt_project()`](bt_project.md) |
| Referred to by | [`bt_draws_log_density()`](bt_draws_log_density.md), [`bt_linear_law()`](bt_linear_law.md) |
| Name also occurs in | none |

## Model and estimand of contrast evidence

Under the encompassing model with likelihood $`p(y\mid X,g)`$ use
the same inclusion event for the prior and posterior of $`T=w^\top X`$.
For equality the alternative is the encompassing model and the null fixes
$`T=t`$ with its conditional nuisance prior. For a strict region
$`A`$ the alternative is the restriction to $`A`$ and the null to
its complement. Return the log marginal likelihood ratio for the alternative.

## Derivation

**Step 1.** Obtain the mixture from [`bt_linear_law()`](bt_linear_law.md) and paired values `x` from [`bt_project()`](bt_project.md).

**Step 2.** At equality, Bayes' rule as in [`bt_density_ratio()`](bt_density_ratio.md) gives

```math
\log BF_{10}=\log\sum_k p_k\varphi_{s_k}(t-m_k)-\log\widehat f_{T\mid y}(t).
```

Here $`\varphi_s`$ is the centered normal density with SD $`s`$.
[`bt_draws_log_density()`](bt_draws_log_density.md) estimates the second term.

**Step 3.** For a strict region, average normal tails and point indicators
with the prior weights. The posterior estimate is the fraction
of selected draws in the region. Both comparisons use raw values,
so rounding can move boundary atoms into the strict region.
Dividing the probability updates of the two regions gives
$`\log BF_{10}=\operatorname{logit}P(A\mid y)-\operatorname{logit}P(A)`$.
Default `groups` uses the original weights and can list cancelled
aliases even though `event` reflects cancellation.

## What must not change

Equality needs an atom-free law. A strict region excludes boundary atoms.

## Decisions

None recorded

## Checks

* `tests/testthat/test-projection.R`
