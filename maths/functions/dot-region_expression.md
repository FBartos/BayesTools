<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Probability of a Boolean region

Combines the inequalities parsed by [`.test_piece()`](dot-test_piece.md) on one inclusion event.

| | |
| --- | --- |
| Function | `.region_expression()` in [R/hypothesis.R](../../R/hypothesis.R) |
| Refers to | [`.test_piece()`](dot-test_piece.md), [`bt_on_bounds()`](bt_on_bounds.md) |
| Referred to by | [`.test_piece()`](dot-test_piece.md) |
| Name also occurs in | `.test_piece()` |

## Model and estimand of Boolean constraints

Let $`B`$ be a Boolean function of intervals on contrasts
$`T_j=w_j^\top X`$. Within the same inclusion event estimate
$`p=P(B)`$, $`q=P(B\mid y)`$ and the log probability update
$`\log q-\log p`$.

## Derivation

**Step 1.** Require the same groups and event. When $`T_j=c_j T`$ share
a direction, take `ref` with largest absolute pivot. Map each
bound by $`c_{\rm ref}/c_j`$, reversing
order and endpoint flags for a negative ratio. Use declared units
when all leaves share that declaration.

**Step 2.** Sort distinct `boundaries` and align rounding with [`bt_on_bounds()`](bt_on_bounds.md).
Each interval indicator is constant on each open cell. Even cells
are singleton bounds. `.region_value()` evaluates the tree on these
flags and separately on the original contrast values at each atom.

```math
p=\sum_{k\in\mathrm{selected}}\mathrm{mass\_cont}_k+\sum_a P(a)1_{B(a)}.
```

Accumulate the complementary cells and atoms in `p_comp`.

**Step 3.** For different directions `.joint_region()` averages the tree over
joint prior rows, aligning every column to its raw bounds with
[`bt_on_bounds()`](bt_on_bounds.md). Both paths average paired posterior indicators
for `q`, aligning only marked posterior atoms.

## What must not change

Preserve dependence. A union counts its intersection once. Use each atom's value in each leaf's units.

## Decisions

None recorded

## Checks

* `tests/testthat/test-hypothesis.R`
