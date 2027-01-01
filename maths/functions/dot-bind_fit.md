<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Inclusion and point masses of sampled rows

Attach structural events to each retained draw.

| | |
| --- | --- |
| Function | `.bind_fit()` in [R/model.R](../../R/model.R) |
| Refers to | [`bt_draws()`](bt_draws.md) |
| Referred to by | [`bt_fit()`](bt_fit.md) |
| Name also occurs in | `bt_fit()`, `bt_refit()` |

## Model and estimand of the fitted population

The population represents $`n`$ joint draws by
$`n^{-1}\sum_r\delta_{(\theta_r,G_r,A_r)}`$ with values $`\theta_r`$,
raw inclusion events $`G_r`$ and atom flags $`A_r`$. Each flag
records whether the selected law fixes the coordinate at a point.
Ordinary auxiliaries and other unclassified monitors retain `NA` (unknown).

## Derivation

1. Select `bindings` in chain order. Set `events` to true for ungated
   groups and to $`G_{rk}=1`$ for an open sampled gate.
2. Select the corresponding prior or null point flag. The fit stores
   mixture indices for each branch separately in `choices`. Use the
   selected branch's component to determine its point flag.
   For structured terms use the declared flags and `.structured_masks()`.
3. Copy each owner's flag to its aliases. Pass `events` and `atoms`
   to [`bt_draws()`](bt_draws.md).

## What must not change

A continuous draw equal to a point value remains continuous. An included
branch can itself be a point.

## Decisions

None recorded

## Checks

`tests/testthat/test-joint-design.R` and `tests/testthat/test-maths-regression.R`
