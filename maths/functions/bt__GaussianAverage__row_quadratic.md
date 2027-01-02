<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Sufficient statistics of the transformed rows

Packs the quadratic used by [`GaussianAverage::cells()`](bt__GaussianAverage__cells.md).

| | |
| --- | --- |
| Function | `bt::GaussianAverage::row_quadratic()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | [`bt::GaussianAverage::cells()`](bt__GaussianAverage__cells.md) |
| Referred to by | [`bt::GaussianAverage::cells()`](bt__GaussianAverage__cells.md) |
| Name also occurs in | `src/gaussian-average.cpp` |

## Model and estimand of the Gaussian quadratic

For the transformed `d` with precision $`W`$, the negative twice
log likelihood up to a constant is $`(y-Xb)^\top W(y-Xb)-\log|W|`$.

## Derivation

1. Expand by rows. Pack the lower triangle of $`X^\top W X`$,
   then $`-X^\top W y`$, $`y^\top W y`$ and $`-\sum_i\log w_i`$ in `state`.

## What must not change

The linear entries have a minus sign. The last two entries depend on the variance gates.

## Decisions

None recorded

## Checks

RoBMA's `tests/testthat/test-gaussian-average.R` checks the integrated Gaussian mixture.
