<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Generalized inverse across jumps and gaps

Implements [`bt_quantile()`](bt_quantile.md) for a mixture.

| | |
| --- | --- |
| Function | `.mixture_quantile()` in [R/mixture.R](../../R/mixture.R) |
| Refers to | [`.mixture_cdf_sign()`](dot-mixture_cdf_sign.md), [`bt_quantile()`](bt_quantile.md) |
| Referred to by | [`.mixture_cdf_sign()`](dot-mixture_cdf_sign.md), [`bt_quantile()`](bt_quantile.md) |
| Name also occurs in | `bt_quantile()` |

## Model and estimand of the first crossing of a mixture CDF

For $`0<p<1`$ seek $`\inf\{x:\sum_j\pi_j F_j(x)\ge p\}`$.
Use the outer support endpoints at zero and one.

## Derivation

1. Below the smallest component quantile every CDF is below `p`.
   At the largest every CDF reaches it. Their range gives `bounds`.
2. At an atom $`a`$ test $`F(a^-)<p\le F(a)`$ with
   [`.mixture_cdf_sign()`](dot-mixture_cdf_sign.md). If the lower bound already reaches `p` it
   is the answer. Otherwise keep a strict lower and weak upper bracket.
3. Bisect, moving the upper bound on equality. Return that bound when
   `mid` cannot split the interval or after 160 iterations.

## What must not change

Return the left edge of a support gap. Near the center of a nonlocal
component, rounded tails can mimic a gap and move the returned
quantile below the true first crossing.

## Decisions

None recorded

## Checks

`tests/testthat/test-component-law.R`, `tests/testthat/test-maths-laws.R`
