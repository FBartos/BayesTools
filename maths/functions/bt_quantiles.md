<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Interpolated quantiles of unweighted draws

Uses the matrix path of `.summarize_columns()` for vectors and matrices.

| | |
| --- | --- |
| Function | `bt_quantiles()` in [R/weighted.R](../../R/weighted.R) |
| Refers to | [`bt_summary()`](bt_summary.md) |
| Referred to by | [`as.data.frame.bt_bf_repetitions()`](as.data.frame.bt_bf_repetitions.md), [`bt_summary()`](bt_summary.md) |
| Name also occurs in | none |

## Model and estimand of unweighted quantiles

Estimate the posterior quantile at probability $`p`$ from the $`n`$
defined values of a column, using the default type 7 sample quantile.

## Derivation

**Step 1.** Sort the values. Assign order statistic $`x_{(i)}`$ probability
$`(i-1)/(n-1)`$ and interpolate. For $`h=1+(n-1)p`$,
$`j=\lfloor h\rfloor`$ and $`r=h-j`$, this gives

```math
Q(p)=(1-r)x_{(j)}+r x_{(\min(j+1,n))}.
```

A single value is its own quantile.

## What must not change

Use the weighted inverse CDF in [`bt_summary()`](bt_summary.md) for population objects.

## Decisions

None recorded

## Checks

* `tests/testthat/test-backend-portability.R`
* `tests/testthat/test-maths-evidence.R`
