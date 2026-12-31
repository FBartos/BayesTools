<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Moments and inverse CDF of a discrete population

Evaluates columns selected by `.summarize_columns()` in [`bt_summary()`](bt_summary.md).

| | |
| --- | --- |
| Function | `bt::weighted_summaries()` in [src/bt_summaries.h](../../src/bt_summaries.h) |
| Refers to | [`bt_summary()`](bt_summary.md) |
| Referred to by | [`bt_summary()`](bt_summary.md) |
| Name also occurs in | `src/api.cpp`, `src/bt_summaries.h` |

## Model and estimand of weighted summaries

Given defined values $`x_i`$ with log masses $`a_i`$, let
$`P(X=x)=\sum_{i:x_i=x}w_i`$ with $`w_i=e^{a_i}/\sum_j e^{a_j}`$.
Report its expectation, population SD and
$`Q(p)=\inf\{x:F(x)\ge p\}`$ for $`0<p\le1`$, with minimum at zero.

## Derivation

**Step 1.** Subtract `peak` before exponentiating. Divide by `total_w` from
`pairwise_prefix()`. Recursing on adjacent sums gives the even
prefixes. Add the next weight for each intervening odd prefix.

**Step 2.** Direct summation gives

```math
\mu=\sum_i w_i x_i,\qquad \sigma=\sqrt{\sum_i w_i(x_i-\mu)^2}.
```

A finite constant gives zero SD. Positive mass at positive infinity
gives infinite mean and undefined SD.

**Step 3.** After sorting, find the first forward prefix at least $`p`$ for
$`p\le1/2`$. Above the median, the desired index satisfies
$`P(X>x)\le1-p<P(X\ge x)`$. Find the first reversed prefix
strictly greater than $`1-p`$. Return the maximum at one.

**Step 4.** To allow for summation error, `eps8` moves the forward threshold
to $`p(1-8\epsilon)`$ and the reverse one to $`(1-p)(1+8\epsilon)`$
for machine precision $`\epsilon`$. Even with this adjustment,
splitting an atom's mass across identical rows can move the reported
quantile to the next value at a CDF jump.

## What must not change

Keep the different equality rules for the two tails. An exact boundary
belongs to the lower value regardless of how its mass is split.

## Decisions

None recorded

## Checks

* `tests/testthat/test-numerical-ownership.R`
* `tests/testthat/test-maths-evidence.R`
