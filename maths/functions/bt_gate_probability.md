<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Marginal probabilities of effective switches

Sums compatible states for [`.model_space()`](dot-model_space.md) and [`bt_r2_law()`](bt_r2_law.md).

| | |
| --- | --- |
| Function | `bt_gate_probability()` in [R/gate-prior.R](../../R/gate-prior.R) |
| Refers to | [`.model_space()`](dot-model_space.md), [`bt_gate_prior()`](bt_gate_prior.md), [`bt_r2_law()`](bt_r2_law.md) |
| Referred to by | [`.gate_log_mass()`](dot-gate_log_mass.md), [`bt_model_inclusion()`](bt_model_inclusion.md) |
| Name also occurs in | `.count_models()`, `.event_log_mass()`, `.model_space()`, `.r2_included()`, `.realized_share_density()`, `bt_gate_mass()`, `bt_total_budget_share()` |

## Model and estimand of a partially observed gate pattern

Under [`bt_gate_prior()`](bt_gate_prior.md) let $`Z`$ be the raw term states and $`T`$ the
total, one if absent. For each row the target is the probability that
$`(TZ,T)`$ agrees with every specified entry of `open`.

## Derivation

**Step 1.** For the open branch sum the joint masses $`P(Z=z,T=1)`$ over
completions. With independent terms an unknown contributes one.
In a count table with $`k`$ known successes and $`m`$ unknowns,
`.gate_pattern_mass()` returns

```math
\sum_{j=0}^m\binom mj p_{k+j},\qquad p_i=P(Z=z,T=1)\ \text{for any }z\text{ of size }i.
```

For a pattern table add each subset sum of the missing strides
to the known index instead.

**Step 2.** Include that branch unless $`T=0`$ is specified. Add $`P(T=0)`$
if allowed and no term requires one.

**Step 3.** `bt_gate_inclusion()` takes one open term at a time. Sum the
cell masses including multiplicity times its indicator, or $`i/n`$
in an exchangeable cell of size index $`i`$. If it is always on given
$`T=1`$, return the total probability exactly.

## What must not change

A missing total allows both branches. A known open term forces the total open.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gate-prior.R`
* `tests/testthat/test-maths-allocation.R`
