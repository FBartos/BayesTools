<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Projection of structural atoms

Projects constant rows in [`bt_project()`](bt_project.md) and prior locations in [`bt_linear_partition()`](bt_linear_partition.md).

| | |
| --- | --- |
| Function | `.exact_dot_matrix()` in [R/linear-exact.R](../../R/linear-exact.R) |
| Refers to | [`bt_linear_partition()`](bt_linear_partition.md), [`bt_project()`](bt_project.md) |
| Referred to by | [`.structured_projection()`](dot-structured_projection.md), [`bt_project()`](bt_project.md) |
| Name also occurs in | `.exact_dot_vec()`, `.structured_projection()`, `bt_project()` |

## Model and estimand of point locations

For a branch with fixed coordinates $`M_{ij}`$, its atom in
contrast $`w`$ is at $`t_i=\sum_j M_{ij}w_j`$.

## Derivation

1. Order by coordinate name. For each rounded product `p` and running
   sum `s` compute `t_s` and `v` by floating addition and subtraction.
   The TwoSum residual recovers the part lost in that addition.
   $`v=t_s-s,\qquad e_s=(s-(t_s-v))+(p-v)`$.
2. Accumulate `err` from these residuals and return `s + err`.
   `.exact_dot_vec()` uses a single row.

## What must not change

Use the same order for prior and posterior atoms. This path compensates sums of rounded products.

## Decisions

None recorded

## Checks

* `tests/testthat/test-ordinates.R`
* `tests/testthat/test-phase-ab-contracts.R`
