<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Full-target correction of a surrogate sweep

Dispatch one group update and record corrections made to its proposal.

| | |
| --- | --- |
| Function | `bt::Kernel::update()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::Kernel::elliptical()`](bt__Kernel__elliptical.md), [`bt::Kernel::gaussian()`](bt__Kernel__gaussian.md), [`bt::Kernel::sweep()`](bt__Kernel__sweep.md), [`bt::eval_likelihood()`](bt__eval_likelihood.md) |
| Referred to by | [`bt::Kernel::elliptical()`](bt__Kernel__elliptical.md), [`bt::Kernel::fit_pca()`](bt__Kernel__fit_pca.md), [`bt::Kernel::sweep()`](bt__Kernel__sweep.md) |
| Name also occurs in | `bt_gaussian_ordinate()`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_average.h`, `src/gaussian_joint.h`, `src/jags-console.cpp`, `src/jags-target.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the corrected transition

Given all other graph nodes, the posterior is
$`\pi(x)\propto p(x)L(x)`$. Assume a reversible proposal kernel
$`q`$ for $`\tilde\pi(x)\propto p(x)T(x)`$ with the same prior
and a deterministic surrogate likelihood positive on the target support.

## Derivation

**Step 1.** Dispatch [`Kernel::gaussian()`](bt__Kernel__gaussian.md) directly. Otherwise use [`Kernel::sweep()`](bt__Kernel__sweep.md)
or [`Kernel::elliptical()`](bt__Kernel__elliptical.md), enabling the grid only for a corrected
group with a hook and no fallback. Without a surrogate no extra
likelihood test is needed.

**Step 2.** Proposal reversibility gives $`q(y,dx)/q(x,dy)=\tilde\pi(x)/\tilde\pi(y)`$
in the ratio of flows. Subtract the coarse log change from the full
log change to get

```math
\mathrm{change}=\log\frac{L(y)T(x)}{L(x)T(y)}.
```

Only the endpoint usage flags matter. A screened finite self-move
can defer and skip the full evaluation.

**Step 3.** For exchange use [`eval_likelihood()`](bt__eval_likelihood.md) at the two endpoints. With
forward auxiliary law $`f`$ and paired reverse law $`g`$, add
$`\log(g/f)`$ to the preceding expression. `step.correction`
already contains the entire result. Accept when log uniform is
below `change`, otherwise restore the graph and `x`.

**Step 4.** Apply any separate shift, scale or budget move to the resulting
state. Outside adaptation count each sweep correction once, including
one simulated attempt if any child drew auxiliaries or reached its cap.

**Step 5.** During adaptation learn widths and optional axes. After 50 ordinary
correction attempts compare the accepted fraction raised to
$`1/d`$ with `threshold`, using at most four directions and one for
elliptical slices. A low rate selects full updates. Freeze this choice
and the widths and axes before retained sampling.

## What must not change

Do not add prior or transport terms a second time. Count attempted
simulation separately from ordinary warm-up and never treat an
auxiliary log ratio as a cached full conditional.

## Decisions

None recorded

## Checks

* `RoBMA/tests/testthat/test-selection-exchange.R`
* `RoBMA/tests/testthat/test-corrected-sampler.R`
* `maths/checks/sampler-maps.py`
