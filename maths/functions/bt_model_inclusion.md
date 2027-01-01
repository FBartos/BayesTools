<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Prior inclusion of the gates of a model

| | |
| --- | --- |
| Function | `bt_model_inclusion()` in [R/gate-prior.R](../../R/gate-prior.R) |
| Refers to | [`bt_gate_probability()`](bt_gate_probability.md), [`bt_total_budget()`](bt_total_budget.md) |
| Referred to by | none |
| Name also occurs in | `.model_space()` |

## Model and estimand of prior inclusion in a model

A gate $`g`$ has an effect if it is open and, for a term of a joint prior with
a total $`t`$, the total is open as well. `bt_model_inclusion()` returns
$`P(g\text{ has an effect})`$, or given an open total with `given`.
`bt_gate_mass()` returns the probability that exactly the stated gates have an effect.

## Derivation

1. Joint priors are independent of each other and of the other gates.
   `bt_gate_inclusion()` gives the margins of a joint prior. A term has an effect only
   with an open total, so that $`P(g\mid t)=P(g)/P(t)`$.
2. A term of [`bt_total_budget()`](bt_total_budget.md) without a gate has an effect whenever the total has.
3. The mass of a configuration is the product of [`bt_gate_probability()`](bt_gate_probability.md) of every
   joint prior and of $`p_g`$ or $`1-p_g`$ for the other gates. With a closed total
   it is the probability of the closed total if no term is open, and zero otherwise.

## What must not change

States of the sampler with a closed total and open terms are one model.

## Decisions

None recorded

## Checks

`tests/testthat/test-gate-prior.R` and `tests/testthat/test-total-budget.R`
