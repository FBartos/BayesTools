<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Triangular solve for a gate pattern

Recovers a regression vector in [`GaussianAverage::cells()`](bt__GaussianAverage__cells.md).

| | |
| --- | --- |
| Function | `bt::Cell::backsolve()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | [`bt::GaussianAverage::cells()`](bt__GaussianAverage__cells.md) |
| Referred to by | none |
| Name also occurs in | `.decompose_pairs()`, `.gram_whiten()`, `src/gaussian-average.cpp` |

## Model and estimand of the triangular solution

For active columns with posterior precision $`LL^\top`$, return
$`x=L^{-\top}b`$ for `rhs` $`b`$.

## Derivation

1. Solve rows of $`L^\top x=b`$ from last to first, subtracting
   known terms before dividing by the diagonal.

## What must not change

Index the active columns only.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
