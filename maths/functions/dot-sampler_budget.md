<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Variance budget in sampler coordinates

| | |
| --- | --- |
| Function | `.sampler_budget()` in [R/gaussian-sampler.R](../../R/gaussian-sampler.R) |
| Refers to | [`bt::budget::log_parts()`](bt__budget__log_parts.md) |
| Referred to by | [`bt_gaussian_sampler()`](bt_gaussian_sampler.md) |
| Name also occurs in | `bt_gaussian_sampler()` |

## Model and estimand of variance budget in sampler coordinates

Given a Beta total, a Dirichlet allocation and optional Beta splits, construct the
state for [`log_parts()`](bt__budget__log_parts.md). A term can use a normalized direction, normal or Laplace
cells, a smooth, or an allocation to random effects.

## Derivation

1. Read concentrations from independent unit-rate Gamma amounts or verify the Beta
   ratios against the remaining concentration. Attach the fixed and random halves of
   each unit and its split.
2. For a directional term claim standard normal coordinates and keep the full design
   map. For a prior scale cell record its column, positive multiplier and gate. A
   group SD instead owns the appropriate loading rows.
3. Record shared gate positions, table bits and `redistribute`. The flag
   distinguishes a removed contribution from a share reassigned to the other open
   terms.

## What must not change

Do not infer independent allocations from the number of factor columns. A curve uses
its random half as coefficient variance.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
