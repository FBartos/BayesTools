<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Warm-up screening before posterior sampling

Choose where to start retaining draws from the model of [`bt_fit()`](bt_fit.md).

| | |
| --- | --- |
| Function | `bt_autofit()` in [R/autofit.R](../../R/autofit.R) |
| Refers to | [`bt_autoextend()`](bt_autoextend.md), [`bt_fit()`](bt_fit.md) |
| Referred to by | [`bt_extension_draws()`](bt_extension_draws.md) |
| Name also occurs in | none |

## Model and estimand of the warm-up rule

With $`m>1`$ chains and at least four warm-up draws per chain,
an enabled `burnin_max_Rhat` requests that the latest block pass
`assess` with the scale ratio limit alone and `required` false.
The automatic limit is $`1.7+0.9/m`$.

## Derivation

1. For automatic screening compute $`(17m+9)/(10m)`$. Request
   `burnin` draws as a temporary sample to obtain the diagnostics.
2. After failure, replace the block with `burnin_extend` further draws
   while permitted by the time and count limits and a block size of
   at least four. Warn if screening ends in failure.
3. Discard the last warm-up block too. Start the requested sample from
   its final state, then apply [`bt_autoextend()`](bt_autoextend.md).

## What must not change

Warm-up blocks never enter posterior summaries. The time limit on
extensions does not suppress the initial sampling run.

## Decisions

None recorded

## Checks

`tests/testthat/test-autofit.R`.
