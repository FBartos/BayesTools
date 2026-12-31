<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint inclusion of budget leaves

Combines the term indicators of [`bt_r2_budget()`](bt_r2_budget.md) for [`bt_gate_prior()`](bt_gate_prior.md).

| | |
| --- | --- |
| Function | `bt_r2_gate_prior()` in [R/r2-budget.R](../../R/r2-budget.R) |
| Refers to | [`bt_gate_dilution()`](bt_gate_dilution.md), [`bt_gate_prior()`](bt_gate_prior.md), [`bt_r2_budget()`](bt_r2_budget.md) |
| Referred to by | [`prior_R2()`](prior_R2.md) |
| Name also occurs in | none |

## Model and estimand of the model prior of one predictor

Let $`T`$ be an optional total switch and $`Z`$ the leaf switches. A
single Beta inclusion law shares its rate, whereas separate laws give
individual probabilities. With a total and no compulsory leaf, require
at least one active leaf among the term gates when present. Conditional
on an open total, the prior weight of a pattern is proportional to

```math
m(Z)\exp[h(Z)]\det(Q(Z)^\top Q(Z))^\delta,
```

where $`m`$ is the admissible base mass, $`h`$ the additional log weight,
$`\delta`$ the dilution power and $`Q`$ the groups of [`bt_gate_dilution()`](bt_gate_dilution.md).

## Derivation

1. Match leaf and total IDs to `gates`. An explicit `rate` replaces
   the shared rate and can include eligible outside gates.
2. For dilution count each design term once by taking the union of
   its fixed and random switches. Project out `base` terms of every
   model. Compulsory terms under a total are `always` on its open
   branch. Multiply rows by $`\sqrt{w_i/\sum w}`$, subtracting an origin
   first when the intercept will be projected out.
3. Add log weights and normalize through [`bt_gate_prior()`](bt_gate_prior.md). Its closed
   branch omits the weights so the marginal total probability stays fixed.

## What must not change

Exclude terms without regression columns from the determinant. Keep
the declared total probability separate from the conditional term law.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gate-prior.R`
* `tests/testthat/test-r2-budget.R`
