<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Existence of absolute prior moments

Identifies the orders that can be used in moment calculations.

| | |
| --- | --- |
| Function | `bt_tail_index()` in [R/laws.R](../../R/laws.R) |
| Refers to | [`.moment_density()`](dot-moment_density.md), [`prior()`](prior.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the moment threshold

For a proper scalar law return $`\sup\{k>0:E|X|^k<\infty\}`$.

## Derivation

1. A surviving tail with density asymptotic to $`C|x|^{-1-a}`$
   contributes a multiple of $`\int_1^\infty t^{k-1-a}\,dt`$.
   This converges exactly for $`k<a`$.
2. Read off $`a`$ from [`prior()`](prior.md) and [`.moment_density()`](dot-moment_density.md). It is
   `df` for Student, inverse chi and inverse moment, one for Cauchy,
   `shape` for inverse gamma and `beta` for beta prime.
3. Two finite bounds remove both tails. Other proper families have all
   positive moments. A positive mixture has finite absolute moment only
   if every component does, giving the minimum index.

## What must not change

At a finite threshold the moment diverges. Zero for an improper kernel
is a sentinel. Its moments are undefined.

## Decisions

None recorded

## Checks

`tests/testthat/test-laws.R`
