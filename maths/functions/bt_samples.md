<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint projection and optional resampling

Selects coordinates of a weighted law for [`bt_summary()`](bt_summary.md) or display.

| | |
| --- | --- |
| Function | `bt_samples()` in [R/samples.R](../../R/samples.R) |
| Refers to | [`.draw_condition()`](dot-draw_condition.md), [`bt_summary()`](bt_summary.md) |
| Referred to by | [`.draw_condition()`](dot-draw_condition.md), [`bt_draws()`](bt_draws.md), [`bt_project()`](bt_project.md) |
| Name also occurs in | `.draw_matrix()`, `.structured_projection()`, `bt_bridge_draws()`, `bt_effect_draws()`, `bt_formula_at()`, `bt_join_samples()`, `bt_project()`, `bt_sample_info()`, `bt_sample_masks()`, `bt_structured_draws()`, `bt_summary()` |

## Model and estimand of a projected posterior

Let $`p_i`$ be the row probabilities from [`.draw_condition()`](dot-draw_condition.md). If the
selected coordinates $`H(x_i)`$ are defined on every retained row,
their joint CDF is $`F(t)=\sum_i p_i I[H(x_i)\le t]`$ with componentwise
comparison. Otherwise the projection retains missing values and their
masks. Condition on joint definedness for a joint CDF. With `na.rm = TRUE`,
[`bt_summary()`](bt_summary.md) conditions each column separately.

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
* `tests/testthat/test-maths-evidence.R`
