<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint projection and optional resampling

Selects coordinates of a weighted law for [`bt_summary()`](bt_summary.md) or display.

| | |
| --- | --- |
| Function | `bt_samples()` in [R/samples.R](../../R/samples.R) |
| Uses | [`.draw_condition()`](dot-draw_condition.md), `.draw_data()`, `.draw_error()`, `.draw_names()`, `.draw_pick()`, `.draw_record()`, `bt_record()` |
| Used by | [`.structured_projection()`](dot-structured_projection.md), `bt_bridge_draws()`, [`bt_effect_draws()`](bt_effect_draws.md), `bt_formula_at()`, `bt_project()`, `bt_sample_info()`, `bt_sample_masks()`, [`bt_structured_draws()`](bt_structured_draws.md), [`bt_summary()`](bt_summary.md) |

## Model and estimand of a projected posterior

Given conditional row probabilities $`p_i`$ from [`.draw_condition()`](dot-draw_condition.md)
and coordinate selection $`H`$, the projected law has CDF
$`F(t)=\sum_i p_i I[H(x_i)\le t]`$ with componentwise comparison.

## Derivation

1. Keep requested columns on the same ordered rows. Without resampling,
   retain their conditional weights.
2. For display, `.draw_pick()` draws $`n`$ independent indices with
   replacement using representable $`p_i`$. The expected count of
   row $`i`$ is $`np_i`$. Each occurrence gets log weight $`-\log n`$
   and the same index is used for every coordinate and mask.

## What must not change

Condition before resampling. A resampled projection may only be narrowed
to columns. Its occurrence order is not a Markov chain.

## Decisions

None recorded

## Checks

* `tests/testthat/test-samples.R`
* `tests/testthat/test-maths-t7.R`
