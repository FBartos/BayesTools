<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior moments and quantiles by column

Dispatches `.summarize_columns()` to matrix statistics or `weighted_summaries()`.

| | |
| --- | --- |
| Function | `bt_summary()` in [R/weighted.R](../../R/weighted.R) |
| Uses | `.check_probs()`, `.draw_error()`, `.draw_names()`, `.summarize_columns()`, `.summary_prob_labels()`, `.valid_ids()`, [`bt_chain_stats()`](bt_chain_stats.md), `bt_sample_info()`, [`bt_samples()`](bt_samples.md) |
| Used by | none |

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
   inverse, even for equal weights. See `weighted_summaries()`.
3. For supplied moment threshold $`\alpha`$, suppress the mean when
   $`\alpha\le1`$ and SD when $`\alpha\le2`$. In the latter case
   pass log values to [`bt_chain_stats()`](bt_chain_stats.md) and suppress both mean errors.
   Diagnostics use the original rows, including missing entries.

## What must not change

A display sample does not recover the complete weighted law. Chain
statistics require actual equal-weight chains in their original order.

## Decisions

None recorded

## Checks

* `tests/testthat/test-backend-portability.R`
* `tests/testthat/test-numerical-ownership.R`
* `tests/testthat/test-maths-t7.R`
