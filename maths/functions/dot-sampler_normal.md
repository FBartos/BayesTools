<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional normal declarations

| | |
| --- | --- |
| Function | `.sampler_normal()` in [R/gaussian-sampler.R](../../R/gaussian-sampler.R) |
| Refers to | [`bt::normal::Sweep::run()`](bt__normal__Sweep__run.md) |
| Referred to by | [`.sampler_intercept()`](dot-sampler_intercept.md), [`bt_gaussian_sampler()`](bt_gaussian_sampler.md) |
| Name also occurs in | `bt_gaussian_sampler()` |

## Model and estimand of conditional normal declarations

Given the gate pattern and scale variables, eligible regression coordinates have a
Gaussian kernel or a flat prior. Their joint posterior also depends on the
integrated likelihood, which couples design columns.

## Derivation

1. Select complete terms, excluding aliases and incompatible nulls. Keep every term
   sharing a structured scale in one declaration or leave them outside this block.
2. Represent direct scales, local and global scales and innovations in the graph
   basis. Record the Gram matrix for a joint prior and the gate odds or joint table
   bit for each term.
3. Append budget cells with their unit scale and any Laplace mixing scale. Pass
   columns, units, scales and the nonidentity Gram matrix to [`normal::Sweep::run()`](bt__normal__Sweep__run.md).

## What must not change

One factor may span several columns under one gate. Keep its covariance and
distinguish direct coordinates from innovations.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
