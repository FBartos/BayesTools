<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Stopping rule for sample extension

Continue the fitted chains under the original posterior.

| | |
| --- | --- |
| Function | `bt_autoextend()` in [R/autofit.R](../../R/autofit.R) |
| Refers to | [`bt_extension_draws()`](bt_extension_draws.md) |
| Referred to by | [`bt_autofit()`](bt_autofit.md) |
| Name also occurs in | `bt_autofit()` |

## Model and estimand of sample extension

Let $`S_k`$ be the retained sample after $`k`$ extensions and
$`F(S_k)`$ the failures returned by `assess` with `required` true.
Return the fit at the first $`k`$ with no failures, elapsed time at
the limit, or $`k`$ equal to `max_extend`.

## Derivation

1. Before each allowed extension evaluate `assess` on all retained draws.
2. If failures remain and time permits, `bt_refit()` appends
   $`n_{k+1}-n_k`$ draws per chain, given by `sample_extend` or
   [`bt_extension_draws()`](bt_extension_draws.md) in automatic mode.

## What must not change

Keep previous sampling draws. A limit can stop extension with failed
checks, including when the last permitted sample has yet to be assessed.

## Decisions

None recorded

## Checks

`tests/testthat/test-autofit.R`.
