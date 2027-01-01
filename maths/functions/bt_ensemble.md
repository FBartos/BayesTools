<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Mixture of empirical model posteriors

Supplies model masses to [`.draw_condition()`](dot-draw_condition.md).

| | |
| --- | --- |
| Function | `bt_ensemble()` in [R/samples.R](../../R/samples.R) |
| Refers to | [`.draw_condition()`](dot-draw_condition.md), [`bt_draws()`](bt_draws.md) |
| Referred to by | [`bt_draws()`](bt_draws.md) |
| Name also occurs in | `bt_sample_info()`, `bt_sample_masks()`, `bt_samples()` |

## Model and estimand of the unconditional ensemble

Given model log masses $`b_m`$ and within-model row probabilities
$`w_{mi}`$ from [`bt_draws()`](bt_draws.md), the joint law assigns mass
$`\alpha_m w_{mi}`$ to row $`i`$ of model $`m`$.

## Derivation

1. Summing out the row gives $`\alpha_m=e^{b_m}/\sum_k e^{b_k}`$.
   Store these log probabilities using `.draw_normalize()` alongside
   the original sources.

## What must not change

A model's contribution is independent of the number of draws used to represent it.

## Decisions

None recorded

## Checks

* `tests/testthat/test-samples.R`
* `tests/testthat/test-maths-evidence.R`
