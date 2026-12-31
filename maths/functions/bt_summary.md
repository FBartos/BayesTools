<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior moments and quantiles by column

Dispatches `.summarize_columns()` to matrix statistics or [`weighted_summaries()`](bt__weighted_summaries.md).

| | |
| --- | --- |
| Function | `bt_summary()` in [R/weighted.R](../../R/weighted.R) |
| Refers to | [`bt::weighted_summaries()`](bt__weighted_summaries.md), [`bt_chain_stats()`](bt_chain_stats.md), [`bt_quantiles()`](bt_quantiles.md) |
| Referred to by | [`bt::weighted_summaries()`](bt__weighted_summaries.md), [`bt_chain_stats()`](bt_chain_stats.md), [`bt_quantiles()`](bt_quantiles.md), [`bt_samples()`](bt_samples.md) |
| Name also occurs in | `src/bt_summaries.h` |

## Model and estimand of posterior summaries

For a posterior quantity $`X`$, estimate $`E[X]`$, its SD and
quantiles. With `na.rm` each column conditions on its own defined event
$`D`$. For a supplied population the distribution is exactly

```math
F_D(t)=\frac{\sum_{i\in D}w_i I(x_i\le t)}{\sum_{i\in D}w_i}.
```

## Derivation

1. Select the defined rows for each column. Leave empty columns missing.
   A matrix uses the ordinary mean, sample SD
   $`\sqrt{\sum_i(x_i-\bar x)^2/(n-1)}`$ and the interpolation of [`bt_quantiles()`](bt_quantiles.md).
2. A population uses the mean and SD under $`F_D`$ and its generalized
   inverse, even for equal weights. See [`weighted_summaries()`](bt__weighted_summaries.md).
3. For supplied moment threshold $`\alpha`$, suppress the mean when
   $`\alpha\le1`$ and SD when $`\alpha\le2`$. In the latter case,
   with chains supplied, [`bt_chain_stats()`](bt_chain_stats.md) estimates ESS and
   $`\widehat R`$ for $`\log X`$. Both mean errors are suppressed.
   All original rows must be finite and strictly positive for these
   diagnostics, even with `na.rm`. Negative values also cause a warning.

## What must not change

A display sample does not recover the complete weighted law. Diagnostics
require equal-weight chains in their original order. The weight check
also accepts resampled rows, whose order cannot support chain diagnostics.

## Decisions

None recorded

## Checks

* `tests/testthat/test-backend-portability.R`
* `tests/testthat/test-numerical-ownership.R`
* `tests/testthat/test-maths-evidence.R`
