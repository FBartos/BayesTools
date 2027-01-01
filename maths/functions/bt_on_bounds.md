<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Point membership at a rounded bound

Aligns structural values with the thresholds used by [`.test_piece()`](dot-test_piece.md) and [`bt_linear_partition()`](bt_linear_partition.md).

| | |
| --- | --- |
| Function | `bt_on_bounds()` in [R/hypothesis.R](../../R/hypothesis.R) |
| Refers to | [`.test_piece()`](dot-test_piece.md), [`bt_linear_partition()`](bt_linear_partition.md) |
| Referred to by | [`.ordered_linear_partition()`](dot-ordered_linear_partition.md), [`.region_expression()`](dot-region_expression.md), [`bt_continuous_support()`](bt_continuous_support.md), [`bt_linear_probability()`](bt_linear_probability.md) |
| Name also occurs in | `.budget_partition()`, `.budget_probability()`, `.connected_support()`, `.joint_region()`, `.ordered_linear_partition()`, `.region_expression()`, `.test_partition()`, `.test_piece()`, `bt_linear_partition()`, `bt_linear_probability()` |

## Model and estimand of rounded point membership

An atom on a bound belongs to its singleton cell. Treat a finite
value $`x`$ as on a finite bound $`b`$ when
$`|x-b|\le 10^{-12}\max(|x|,|b|)`$.

## Derivation

Replace matching values by each bound in turn so that equality tests assign the atom to the boundary cell.

## What must not change

Preserve the relative scale. A zero bound has no absolute tolerance.

## Decisions

None recorded

## Checks

* `tests/testthat/test-hypothesis.R`
