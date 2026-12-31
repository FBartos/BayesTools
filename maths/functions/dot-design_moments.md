<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Training means and sample standard deviations

[`bt_design()`](bt_design.md) uses these moments for scaling, shifts and reference grids.

| | |
| --- | --- |
| Function | `.design_moments()` in [R/design.R](../../R/design.R) |
| Refers to | [`bt_design()`](bt_design.md) |
| Referred to by | [`bt_design()`](bt_design.md), [`bt_grid()`](bt_grid.md) |
| Name also occurs in | `.design_build()`, `.design_references()`, `.design_shift()` |

## Model and estimand of frequency moments

For training values $`x_{ij}`$ with nonnegative frequencies $`w_i`$
(default one) and $`N=\sum_i w_i`$, the targets are

```math
\bar x_j=\frac{\sum_i w_i x_{ij}}{N},\qquad s_j=\sqrt{\frac{\sum_i w_i(x_{ij}-\bar x_j)^2}{N-1}}.
```

## Derivation

1. Repeating each row an integer number of times gives these two sums.
   The same formulas define fractional frequencies. `n` is the total mass.
2. `keep` excludes zero weights. For constant supported values the mean
   equals that value exactly. `sds` is undefined for $`N\le1`$.

## What must not change

Normalizing the frequencies changes the sample variance. They do not
multiply the likelihood.

## Decisions

None recorded

## Checks

`tests/testthat/test-maths-factor-maps.R`.
