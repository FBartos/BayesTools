<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Ownership of a random variance

| | |
| --- | --- |
| Function | `.sampler_components()` in [R/gaussian-sampler.R](../../R/gaussian-sampler.R) |
| Refers to | [`.sampler_intercept()`](dot-sampler_intercept.md), [`bt_gaussian_sampler()`](bt_gaussian_sampler.md) |
| Referred to by | [`bt_gaussian_sampler()`](bt_gaussian_sampler.md), [`bt_r2_budget()`](bt_r2_budget.md) |
| Name also occurs in | `bt_gaussian_sampler()` |

## Model and estimand of ownership of a random variance

In a latent logistic or count likelihood with fixed row augmentation, a random
budget half scales a single gated slope or a uniform partition across two or three
nested intercepts. Target the conditional posterior given the other coefficients and
correlations.

## Derivation

1. [`bt_gaussian_sampler()`](bt_gaussian_sampler.md) admits one sweep without redistribution, joint gate
   weights or correlation updates. Read the ordered loading rows from the declared
   unit. A slope owns both entries of row two of a two-axis factor.
2. For $`m`$ intercepts the conditional remainder shares of a uniform Dirichlet
   have independent $`\mathrm{Beta}(1,m-j)`$ laws. Claim precisely these `sticks`.
   Claim all component gates together only for independent prior odds one, or none
   for compulsory intercepts.
3. A row intercept on the count scale can exchange variance with reciprocal shape if
   the graph has an inverse gamma shape prior and [`.sampler_intercept()`](dot-sampler_intercept.md) supplies
   the translation. The native sampler checks the actual nested maps.

## What must not change

Do not infer a uniform partition from the number of terms. The Beta parameters, gate
law and scale must match the likelihood.

## Decisions

None recorded

## Checks

`maths/checks/variance-components.py` and
`tests/testthat/test-variance-components.R`.
