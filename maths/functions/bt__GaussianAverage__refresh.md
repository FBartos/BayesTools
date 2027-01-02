<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Row variances for diagonal random effects

Builds `mult` at fixed stick fractions.

| | |
| --- | --- |
| Function | `bt::GaussianAverage::refresh()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `src/budget_sweep.h`, `src/gaussian-average.cpp`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the diagonal multiplier

Conditional on `sticks` and a selected residual variance, row $`i`$
receives $`k\sum_j p_j D_{ij}`$ times that variance, where `diagonal`
contains the component diagonals $`D`$ and the shares sum to one.

## Derivation

1. Start `rest` at one. Component $`j`$ takes fraction `a` of `rest`.
2. Add its contribution to `mult` and reduce `rest` by that share.
   The final fraction is one.

## What must not change

The factor `k` makes equal shares reproduce the sum of the diagonals.

## Decisions

None recorded

## Checks

RoBMA's `tests/testthat/test-gaussian-average.R` fits a diagonal model with the graph likelihood check.
