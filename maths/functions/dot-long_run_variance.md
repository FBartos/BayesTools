<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Long-run variance of a chain average

Estimates the variance coefficient used by [`bt_mean_mcse()`](bt_mean_mcse.md) and `chain_mean_mcse()`.

| | |
| --- | --- |
| Function | `.long_run_variance()` in [R/mcse.R](../../R/mcse.R) |
| Refers to | [`bt_mean_mcse()`](bt_mean_mcse.md) |
| Referred to by | [`bt_mean_mcse()`](bt_mean_mcse.md) |
| Name also occurs in | `bt_mean_mcse()` |

## Model and estimand of the autocorrelation correction

Let a stationary scalar chain have autocovariances $`\gamma_k`$ with
summable absolute values. The target is

```math
L=\lim_{n\to\infty} n\,\mathrm{Var}(\bar X_n)=\gamma_0+2\sum_{k\ge1}\gamma_k.
```

## Derivation

**Step 1.** Counting pairs at distance $`k`$ gives
$`n\,\mathrm{Var}(\bar X_n)=\gamma_0+2\sum_{k=1}^{n-1}(1-k/n)\gamma_k`$.
Group consecutive correlations starting at zero. For
$`P_j=\rho_{2j}+\rho_{2j+1}`$, this gives $`L=\gamma_0(2\sum_j P_j-1)`$.

**Step 2.** With $`d_i=x_i-\bar x`$, `acf` estimates $`\rho_k`$ by
$`\sum_{i=1}^{n-k}d_i d_{i+k}/\sum_i d_i^2`$. Use complete pairs
through lag $`\min(n-1,\lceil 8\sqrt n\rceil)`$. Stop before the
first nonpositive pair and enforce monotonicity by running minima.

**Step 3.** For sample variance $`s^2`$, return

```math
s^2\max\left(1,2\sum_{j\ \mathrm{retained}}\min_{0\le i\le j}\widehat P_i-1\right).
```

Use just $`s^2`$ for fewer than four scores or variance no larger
than $`(\epsilon\bar x)^2`$ for machine precision $`\epsilon`$.

## What must not change

The independent-draw floor can exceed the long-run variance of an
anticorrelated chain. Never form pairs across chain boundaries.

## Decisions

None recorded

## Checks

* `tests/testthat/test-mcse.R`
* `tests/testthat/test-maths-evidence.R`
