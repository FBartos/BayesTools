<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Disjoint cells of a scalar law

Converts the tail and atom probabilities for [`bt_linear_partition()`](bt_linear_partition.md) to interval masses.

| | |
| --- | --- |
| Function | `bt_partition_cells()` in [R/linear-probability.R](../../R/linear-probability.R) |
| Refers to | [`bt_linear_partition()`](bt_linear_partition.md) |
| Referred to by | [`.ordered_linear_partition()`](dot-ordered_linear_partition.md), [`bt_linear_partition()`](bt_linear_partition.md) |
| Name also occurs in | `.budget_partition()`, `.ordered_linear_partition()`, `bt_linear_partition()` |

## Model and estimand of interval and singleton probabilities

For increasing $`t_i`$, partition the real line into singleton
thresholds and the open intervals between and outside them.
Write $`L_i=P(T<t_i),R_i=P(T>t_i),A_i=P(T=t_i)`$.

## Derivation

1. The outside masses are $`L_1,R_m`$ and even cells have mass $`A_i`$.
   Subtract nested events for each interior interval.
   $`P(t_i<T<t_{i+1})=L_{i+1}-L_i-A_i=R_i-R_{i+1}-A_{i+1}`$.
2. Use `right_diff` if $`R_i<L_{i+1}`$ and `left_diff` otherwise.
   Allow $`10^{-5}`$ discrepancies in monotonicity and total mass.
   Replace accepted negative cell masses by zero without renormalizing.
   Without thresholds return one.

## What must not change

Each boundary mass enters exactly one cell.

## Decisions

None recorded

## Checks

* `tests/testthat/test-hypothesis.R`
* `tests/testthat/test-maths-hypotheses.R`
