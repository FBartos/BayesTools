<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Compare a mixture probability with the quantile level

Supplies monotone comparisons to [`.mixture_quantile()`](dot-mixture_quantile.md).

| | |
| --- | --- |
| Function | `.mixture_cdf_sign()` in [R/mixture.R](../../R/mixture.R) |
| Refers to | [`.mixture_cdf_eval()`](dot-mixture_cdf_eval.md), [`.mixture_quantile()`](dot-mixture_quantile.md) |
| Referred to by | [`.mixture_cdf_eval()`](dot-mixture_cdf_eval.md), [`.mixture_quantile()`](dot-mixture_quantile.md) |
| Name also occurs in | `.mixture_quantile()` |

## Model and estimand of a signed CDF difference

Return the sign of $`F(x)-p`$, replacing $`F(x)`$ by
$`F(x^-)=P(X<x)`$ for `strict`.

## Derivation

**Step 1.** For the left limit give coincident atoms zero numerator.
Let `left_mask` select $`L=\{j:F_j(x)>1/2\}`$ after that
replacement. Let $`R`$ be its complement and $`W_A=\sum_{j\in A}w_j`$.

**Step 2.** Write $`F_j=1-S_j`$ in $`L`$ and multiply by the total weight.

```math
W[F(x)-p]=W_L(1-p)-W_Rp+\sum_{j\in R}w_j F_j(x)-\sum_{j\in L}w_j S_j(x).
```

`dd_delta` holds the first two terms using the arithmetic of
[`.mixture_cdf_eval()`](dot-mixture_cdf_eval.md). With no remaining tails compare the rounded
ratio $`W_L/W`$ directly to `p`.

**Step 3.** Otherwise add the magnitude of `delta` to the side of its sign.
`.mixture_logsum()` sums each side as
$`m+\log\sum_i e^{l_i-m}`$ on the log scale with `peak`
$`m=\max_i l_i`$. An empty side has log mass $`-\infty`$.
Compare `log_pos` to `log_neg`.

## What must not change

Keep the small tails even when a component CDF rounds to one.
The left limit retains the full denominator.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-laws.R`, `tests/testthat/test-component-law.R`
