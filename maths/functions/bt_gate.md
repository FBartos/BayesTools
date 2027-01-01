<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior for an optional term

Pairs an active law with the inclusion declaration used by `prior_spike_and_slab()`.

| | |
| --- | --- |
| Function | `bt_gate()` in [R/budget.R](../../R/budget.R) |
| Refers to | [`bt_gate_mean()`](bt_gate_mean.md) |
| Referred to by | [`bt_gate_mean()`](bt_gate_mean.md) |
| Name also occurs in | `bt_factor_contrasts()`, `bt_rescale()`, `bt_spike_gate()`, `prior_spike_and_slab()` |

## Model and estimand of a gated prior

With inclusion $`I\mid P\sim\mathrm{Bernoulli}(P)`$, the active
term has `law` and exclusion selects the model's null. For a scalar
spike at zero and active law $`H`$, the marginal measure is
$`(1-\pi)\delta_0+\pi H`$ with $`\pi=E[P]`$.

## Derivation

1. Condition on `probability` and sum over the two states. Taking
   expectations replaces $`P`$ by [`bt_gate_mean()`](bt_gate_mean.md) for this gate.
   For a zero spike and positive integer $`k`$, this gives
   $`E[X^k]=\pi E_H[X^k]`$ when finite.

## What must not change

Keep the inclusion event even when the active law has atoms.
The declaration leaves joint gating to the compiler.

## Decisions

None recorded

## Checks

`tests/testthat/test-structured-laws.R`, `tests/testthat/test-r2-budget.R`
