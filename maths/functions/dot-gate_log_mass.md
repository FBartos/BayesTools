<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior log mass on sampler states

Supplies the gate contribution to bridge scores and prior projections.

| | |
| --- | --- |
| Function | `.gate_log_mass()` in [R/gate-prior.R](../../R/gate-prior.R) |
| Uses | `.gate_priors()`, `.gate_table_mass()`, [`prior()`](prior.md) |
| Used by | [`.bridge_declared_states()`](dot-bridge_declared_states.md), [`.bridge_discrete_partition()`](dot-bridge_discrete_partition.md), [`.gate_log_prior()`](dot-gate_log_prior.md), [`.linear_states()`](dot-linear_states.md), [`bt_gaussian_ordinate()`](bt_gaussian_ordinate.md) |

## Model and estimand of the raw gate marginal

Let $`A`$ be the gates supplied by a caller and $`Z`$ all raw switches,
including any totals. The score for row $`z_A`$ is

```math
\log P(Z_A=z_A)=\log\sum_{z_{-A}}P(Z_A=z_A,Z_{-A}=z_{-A}).
```

## Derivation

1. Independent prior groups factor, so add their log probabilities.
   An isolated Bernoulli gate adds $`\log p`$ or $`\log(1-p)`$.
2. For each table `.gate_table_mass()` selects the total's half by
   `offset`, or adds both halves if absent. `.gate_pattern_mass()`
   sums compatible raw term patterns before taking the logarithm.

## What must not change

A closed total leaves raw states distinct. Collapsing them as in
[`bt_gate_probability()`](bt_gate_probability.md) would change a joint score.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gate-prior.R`
