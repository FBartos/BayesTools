<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Distribution of a sum over open gates

Computes the concentration mixtures used by `.r2_open_shapes()`.

| | |
| --- | --- |
| Function | `bt_gate_sum()` in [R/gate-prior.R](../../R/gate-prior.R) |
| Uses | `.draw_integer()`, `.gate_check()`, `.gate_open_cells()`, `.gate_sums()`, `.gauss_rule()`, `.law_scalar()`, `.model_stop()` |
| Used by | `.r2_open_shapes()` |

## Model and estimand of a conditional sum of gate values

For the law of [`bt_gate_prior()`](bt_gate_prior.md), condition on the effective switches
in `given` being open (event $`A`$). With total $`T`$ (one if absent),
term states $`Z`$, `values` $`v`$ and `offset` $`b`$, the target is

```math
P(Y=y\mid A),\qquad Y=T(b+\sum_j v_j Z_j).
```

## Derivation

**Step 1.** Start at zero and branch on each term, suppressing the closed
branch if required by $`A`$. `merge` combines equal sums to twelve
significant digits. Carry Bernoulli masses or counts by number
open. Multiply counts by their open-total per-pattern mass.
For unequal table weights enumerate allowed subset sums directly.

**Step 2.** Add $`b`$ on this branch. Add a zero of mass $`P(T=0)`$ only without
conditioning, merge again and normalize by the surviving mass.

**Step 3.** Preserve zero and the nonzero extremes of a positive sum. For too
many interior values `.gauss_rule()` works on their logs (on values
when negatives occur). Center and scale to $`z`$ in $`[-1,1]`$.
Starting with $`q_1=\sqrt{w/\sum w}`$, project multiplication by
$`z`$ onto the first $`m`$ orthonormal polynomial vectors. `a` gives
the diagonal inner products and `b` the residual norms of `J`.

**Step 4.** A path from coordinate one out of this tridiagonal matrix and back
needs at least $`2m`$ steps. Thus for $`k<2m`$ the moment is

```math
(\sum_i w_i)e_1^\top J^k e_1=(\sum_i w_i)\sum_j U_{1j}^2\lambda_j^k,\qquad J=U\mathrm{diag}(\lambda)U^\top.
```

Undo the scaling and any log transform of the nodes.

## What must not change

Keep the total's zero separate until the offset is applied.
Compression preserves polynomial moments on the chosen scale, not every event.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gate-prior.R`
* `tests/testthat/test-r2-budget.R`
