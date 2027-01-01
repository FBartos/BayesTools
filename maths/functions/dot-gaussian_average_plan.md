<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Binding the Gaussian part of a mixture

Validates the row basis and the ordering of scalar graph sites.

| | |
| --- | --- |
| Function | `.gaussian_average_plan()` in [R/gaussian-average.R](../../R/gaussian-average.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `bt_sampler_program()` |

## Model and estimand of the Gaussian declaration

Conditional on the Gaussian labels of a nine-branch mixture, rows
have a gated linear predictor, optional positive slope and Gaussian group
innovations. The plan describes the same observations as the fitted graph.

## Derivation

1. Read the response, `p` fixed columns and two slope columns of
   `design`. Its remaining columns give one or two sets of loadings.
2. With `q` coefficients per group, count `q` innovations for each
   group and each parent. A nested group must have one parent.
3. Align `nodes` with the branch, slope, slab, gate, SD, shape and
   innovation sites. Check zero spikes and the switches of split scales.

## What must not change

The caller owns the transformed likelihood and prior families. Dormant slabs are still graph nodes.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-average.R` and `maths/checks/gaussian-average.py`.
