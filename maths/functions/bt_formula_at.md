<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Formula contribution at supplied settings

| | |
| --- | --- |
| Function | `bt_formula_at()` in [R/regression.R](../../R/regression.R) |
| Refers to | [`bt_contributions()`](bt_contributions.md) |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the formula value

For each joint coefficient draw $`r`$ and predictor setting $`i`$,
return the original formula value $`\eta_{ri}=\sum_j X_{ij}m_{rj}b_{rj}`$.
It excludes replacement expressions, offsets and group effects, so it
can differ from the fitted predictor.

## Derivation

Multiply the rows from [`bt_contributions()`](bt_contributions.md) by the transpose of the
training matrix or the matrix `bt_design_at()` makes with the fitted basis.

## Decisions

None recorded

## Checks

`tests/testthat/test-joint-design.R` and `tests/testthat/test-maths-regression.R`
