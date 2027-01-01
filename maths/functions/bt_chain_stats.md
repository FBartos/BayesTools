<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Spectral error, effective sample size and potential scale reduction

Computes column diagnostics for [`bt_summary()`](bt_summary.md) using the definitions in coda.

| | |
| --- | --- |
| Function | `bt_chain_stats()` in [R/mcse.R](../../R/mcse.R) |
| Refers to | [`bt_mean_mcse()`](bt_mean_mcse.md), [`bt_summary()`](bt_summary.md) |
| Referred to by | [`.bridge_discrete_diagnostics()`](dot-bridge_discrete_diagnostics.md), [`bt_check_convergence()`](bt_check_convergence.md), [`bt_summary()`](bt_summary.md) |
| Name also occurs in | `bt_summary()` |

## Model and estimand of chain diagnostics

For $`k`$ independent stationary chains of length $`n`$ targeting
a scalar posterior, estimate the pooled mean's sampling SD, its ratio
to the marginal SD and the sum of chainwise independent sample sizes
with equivalent precision. Potential scale reduction compares the
estimated marginal scale to the within-chain scale.

## Derivation

**Step 1.** For each chain fit an autoregression as in `spectrum0.ar()`. Its
zero-frequency variance is $`L_j=\sigma_{\epsilon,j}^2/(1-\sum_l a_{jl})^2`$
from the innovation variance and the squared gain at frequency zero.
If `all.equal()` treats the residual SD about a fitted line as zero,
coda sets the spectrum to zero. A change of units can therefore
reduce both estimated error and ESS to zero for a varying trace.

**Step 2.** Independence gives `MCMC_error` $`=\sqrt{\bar L/(kn)}`$. Divide
by the pooled sample SD for `MCMC_SD_error`. Equating
$`s_j^2/N_j=L_j/n`$ gives `ESS` $`=\sum_j n s_j^2/L_j`$
for within-chain sample variances $`s_j^2`$. A zero spectrum
contributes zero by convention.

**Step 3.** For multiple chains let $`W`$ average $`s_j^2`$ and let
$`B=n\,\mathrm{var}(\bar x_j)`$. Pool within and between variation
and allow for estimating the mean.

```math
V=(1-1/n)W+(1+1/k)B/n,\qquad R_0=\sqrt{V/W}.
```

**Step 4.** Two-valued draws use $`R_0`$. Otherwise `gelman.diag()` uses all
retained draws and the univariate correction
$`R_0\sqrt{(\nu+3)/(\nu+1)}`$ with
$`\nu=2V^2/\widehat{\mathrm{Var}}(V)`$ from its variance estimate.

**Step 5.** For the correction let $`u_j`$ denote chain means and $`\bar u`$
their average. With sample variances and covariances across chains,
the estimates for $`W`$, $`B`$ and their covariance are

```math
v_W=\mathrm{var}(s_j^2)/k,\quad v_B=2B^2/(k-1),\quad c_{WB}=(n/k)\mathrm{cov}(s_j^2,(u_j-\bar u)^2).
```

Applying the variance of a linear combination with $`a=1-1/n`$
and $`b=(1+1/k)/n`$ gives

```math
\widehat{\mathrm{Var}}(V)=a^2v_W+b^2v_B+2ab c_{WB}.
```

If the variance estimate is zero with positive $`V`$, the correction
is undefined in coda and the ratio is missing. Chains frozen at
distinct values give infinite errors and scale ratio.

## What must not change

Use the full chains without a second burn-in. These spectral errors
do not use the conservative floors of [`bt_mean_mcse()`](bt_mean_mcse.md).

## Decisions

None recorded

## Checks

* `tests/testthat/test-mcse.R`
