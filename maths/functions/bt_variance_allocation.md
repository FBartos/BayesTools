<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Nested allocations of random-effect variance

Writes child SDs into a [`bt_program()`](bt_program.md) from `random_variance_allocation()` declarations.

| | |
| --- | --- |
| Function | `bt_variance_allocation()` in [R/allocation.R](../../R/allocation.R) |
| Refers to | [`bt_gate_mean()`](bt_gate_mean.md), [`bt_program()`](bt_program.md) |
| Referred to by | [`bt_program()`](bt_program.md) |
| Name also occurs in | none |

## Model and estimand of the variance passed to a child

At each split, conditional on the incoming SD $`T`$, draw independent
Dirichlet fractions across splits, $`P\sim\mathrm{Dirichlet}(\alpha)`$
within this split. Write $`G_i`$ for a child's Bernoulli gate, one for an
ungated child. The split allocates $`mT^2`$ before exclusion, where
$`m=1`$ preserves total variance and $`m=K`$ preserves mean variance
over the $`K`$ declared children. Removal discards a closed child's share.
Redistribution preserves the whole amount whenever any child is open.

## Derivation

**Step 1.** `bt_allocation_tree()` counts blocks or distinct SD labels as
`children`, sets `multiplier` to $`m`$ and obtains $`\alpha`$ in this
order from `bt_allocation_weights()` (default one each).
[`bt_gate_mean()`](bt_gate_mean.md) integrates each gate's own rate for the independent
reference law. A joint prior can change its inclusion probability.

**Step 2.** `walk` forms `fractions` $`F_i=G_iP_i`$ using the partition of
[`bt_program()`](bt_program.md). For redistribution, conditional on a nonempty open
set, dividing the open Gamma amounts by their own sum leaves a
Dirichlet law with just their shapes. Thus `denominator` is

```math
D=1\ \text{for removal},\qquad D=\sum_i F_i+\mathbf{1}_{\sum_i G_i=0}\ \text{for redistribution}.
```

**Step 3.** The child variance is $`T^2mF_i/D`$. Multiply both `node` and any
`relative` SD by `share` $`=\sqrt{mF_i/D}`$. Recursion multiplies
these factors along the path. Repeated labels read the same SD.

## What must not change

Count the original children for the mean. Test for an empty split by
gate count. Keep the entire ancestor gate path even when a child splits again.

## Decisions

None recorded

## Checks

* `tests/testthat/test-allocation.R`
* `tests/testthat/test-maths-allocation.R`
