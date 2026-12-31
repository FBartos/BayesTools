<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint empirical law of retained rows

Builds one source for [`bt_ensemble()`](bt_ensemble.md) or [`bt_samples()`](bt_samples.md).

| | |
| --- | --- |
| Function | `bt_draws()` in [R/samples.R](../../R/samples.R) |
| Refers to | [`bt_ensemble()`](bt_ensemble.md), [`bt_samples()`](bt_samples.md) |
| Referred to by | [`.bind_fit()`](dot-bind_fit.md), [`bt_ensemble()`](bt_ensemble.md) |
| Name also occurs in | `.bind_fit()`, `.draw_matrix()`, `as.matrix.bt_draws()`, `bt_bridge_draws()`, `bt_ensemble()`, `bt_sample_info()`, `bt_samples()`, `bt_structured_rng()` |

## Model and estimand of row probabilities

For joint draws $`x_i`$ from a fit or simulation and log weights
$`a_i`$, the empirical law is $`\sum_i w_i\delta_{x_i}`$ where
$`w_i=e^{a_i}/\sum_j e^{a_j}`$. By default each row has mass $`1/N`$.

## Derivation

**Step 1.** Stack chains in order, preserving the original iteration for each row.
For recorded start $`s`$ and thinning $`h`$, row $`i`$ within
a chain has iteration $`s+(i-1)h`$.

**Step 2.** `.draw_normalize()` subtracts $`b=\max_i a_i`$ from every log weight.
The common factor cancels, giving

```math
\log w_i=a_i-b-\log\sum_j\exp(a_j-b).
```

**Step 3.** Attach constants as point masses to each row. Carry `events`,
`defined` and `atoms` in the same order, including for zero-weight rows.

## What must not change

A repeated value alone cannot identify a structural atom or an event.
Normalize over all retained rows, including chains of different lengths.

## Decisions

None recorded

## Checks

* `tests/testthat/test-samples.R`
* `tests/testthat/test-maths-evidence.R`
