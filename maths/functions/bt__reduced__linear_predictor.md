<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Linear predictor given standard normal innovations

Used by [`.rows_code()`](dot-rows_code.md) and by the latent sampler after drawing effects.

| | |
| --- | --- |
| Function | `bt::reduced::linear_predictor()` in [src/latent_rows.h](../../src/latent_rows.h) |
| Refers to | [`.rows_code()`](dot-rows_code.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md), [`bt_rows()`](bt_rows.md) |
| Referred to by | [`.rows_code()`](dot-rows_code.md), [`LatentSampler::update()`](LatentSampler__update.md), [`bt::ReducedSampler::predict()`](bt__ReducedSampler__predict.md), [`bt::rows::Predict::evaluate()`](bt__rows__Predict__evaluate.md) |
| Name also occurs in | `src/gaussian-nodes.cpp`, `src/latent_rows.h`, `src/reduced-sampler.cpp`, `src/row_nodes.h` |

## Model and estimand of a realized predictor

For independent $`z_{bg}\sim N(0,I)`$ and loading factors $`A_b`$,
let $`u_{bg}=sA_b z_{bg}`$. Return the conditional predictor

```math
\eta_i=o_i+X_i\beta+\sum_b Z_{ib}u_{b,g_b(i)}.
```

Here `sd` is $`s`$, the Student scale in [`bt_latent_gaussian()`](bt_latent_gaussian.md)
and one for its count and binomial models. [`bt_rows()`](bt_rows.md) supplies
the unit of each predictor separately.

## Derivation

1. `unpack_loadings` expands each triangular factor including copies.
   Multiplication gives covariance $`s^2 A_b A_b^\top`$. The input
   `z` indexes groups fastest within each axis.
2. `u` stores the resulting effects by group. Select the group's
   axes and add their dot product with `Z` to the fixed predictor.
   With membership weights $`M_{ig}`$, the expanded design uses
   $`Z_{ij}M_{ig}`$ and repeats the loading factor across groups.

## What must not change

Apply the unit once, only to the random part. Preserve shared group indices.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-latent-sampler.R`
