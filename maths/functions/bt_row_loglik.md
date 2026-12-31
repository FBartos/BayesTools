<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional log likelihood by observation and draw

Scores a [`bt_rows()`](bt_rows.md) model at supplied predictors and scalars.

| | |
| --- | --- |
| Function | `bt_row_loglik()` in [R/rows.R](../../R/rows.R) |
| Refers to | [`bt::rows::log_density()`](bt__rows__log_density.md), [`bt_rows()`](bt_rows.md) |
| Referred to by | [`.rows_code()`](dot-rows_code.md), [`bt::rows::Data::gather()`](bt__rows__Data__gather.md), [`bt::rows::log_density()`](bt__rows__log_density.md), [`bt_rows()`](bt_rows.md) |
| Name also occurs in | `src/row-families.cpp`, `src/row_families.h` |

## Model and estimand of pointwise row scores

For draw $`s`$, condition on all predictors including offsets and
realized effects, and on all scalar parameters $`\theta_s`$. Return

```math
\ell_{is}=\log f(y_i\mid\eta_{is},\theta_s)
```

with respect to counting measure for discrete outcomes and Lebesgue
measure on the response for continuous ones.

## Derivation

1. `linear` stacks the predictors in declaration order. `scalar`
   stacks log parameters except for the unchanged thresholds.
2. `bt_row_values` gathers the parameters of each row within a draw,
   then adds `constant` to [`bt::rows::log_density()`](bt__rows__log_density.md). With `average`,
   the scale of a row depends on all scale predictors in that column.

## What must not change

Keep all likelihood constants and exclude priors, including the
normalization for ordering. Never integrate over effects here.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-maths-likelihood-kernels.R`
