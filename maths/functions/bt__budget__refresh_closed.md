<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint update of units with no open part

Refreshes their total, proportions and splits.

| | |
| --- | --- |
| Function | `bt::budget::refresh_closed()` in [src/budget_sweep.h](../../src/budget_sweep.h) |
| Refers to | [`bt::budget::Envelope::build()`](bt__budget__Envelope__build.md), [`bt::budget::conditional()`](bt__budget__conditional.md), [`bt::budget::log_parts()`](bt__budget__log_parts.md), [`bt_program()`](bt_program.md) |
| Referred to by | [`bt::ReducedSampler::sweep()`](bt__ReducedSampler__sweep.md), [`bt_budget_chain()`](bt_budget_chain.md) |
| Name also occurs in | `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/reduced-sampler.cpp` |

## Model and estimand of the closed units

Condition on the gates and all open units. Entirely closed units
$`C`$ have no likelihood term. Preserve their conditional prior from
[`log_parts()`](bt__budget__log_parts.md). Let $`x=\sum_{j\in C}v_j`$, $`B=\sum_{j\in C}\alpha_j`$
and `rest` $`=S`$ be the sum of the remaining amounts.

## Derivation

**Step 1.** Setting $`v_j=x p_j`$ for the closed units has Jacobian
$`x^{|C|-1}`$. Thus the product of their amount powers yields
$`x^{B-1}\prod_{j\in C}p_j^{\alpha_j-1}`$ including the Jacobian.
The splits remain independent Betas.

**Step 2.** For removal, or if all units are closed, the density in $`x`$ is

```math
p(x\mid S)\propto x^{B-1}(S+x)^{a-A}(1+S+x)^{-a-b}.
```

With redistribution and $`S>0`$, the signal total stays at $`S`$,
leaving $`x^{B-1}(S+x)^{-A}`$. The change to half log total
multiplies by $`2x`$. Use the independence step of [`Envelope::build()`](bt__budget__Envelope__build.md).

**Step 3.** Even on rejection, normalize independent unit-rate Gamma draws of
shapes $`\alpha_j`$ to redraw the Dirichlet proportions, and pairs
of shapes $`c_j,d_j`$ for splits, by the partition in [`bt_program()`](bt_program.md).

## What must not change

A closed half with an open partner is outside this group. Its conditional
law is given by [`budget::conditional()`](bt__budget__conditional.md).

## Decisions

None recorded

## Checks

* `tests/testthat/test-gaussian-sampler.R`
* `tests/testthat/test-maths-budget-gates.R`
