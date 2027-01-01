<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Posterior updates for a reduced regression

Declares the conditional updates and the graph coordinates they own.

| | |
| --- | --- |
| Function | `bt_gaussian_sampler()` in [R/gaussian-sampler.R](../../R/gaussian-sampler.R) |
| Refers to | [`.sampler_budget()`](dot-sampler_budget.md), [`.sampler_components()`](dot-sampler_components.md), [`.sampler_direct()`](dot-sampler_direct.md), [`.sampler_normal()`](dot-sampler_normal.md), [`bt::ReducedSampler::component_step()`](bt__ReducedSampler__component_step.md), [`bt::ReducedSampler::joint_coefficients()`](bt__ReducedSampler__joint_coefficients.md), [`bt::ReducedSampler::update()`](bt__ReducedSampler__update.md), [`bt_gaussian()`](bt_gaussian.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md), [`bt_rows()`](bt_rows.md) |
| Referred to by | [`.sampler_components()`](dot-sampler_components.md), [`bt::ReducedSampler::coefficients()`](bt__ReducedSampler__coefficients.md), [`bt::ReducedSampler::read()`](bt__ReducedSampler__read.md), [`bt::ReducedSampler::update()`](bt__ReducedSampler__update.md), [`bt::ReducedSampler::update_components()`](bt__ReducedSampler__update_components.md), [`bt::normal::Rescaled::operator()`](bt__normal__Rescaled__operator.md), [`bt::normal::Sweep::run()`](bt__normal__Sweep__run.md), [`bt_latent_gaussian()`](bt_latent_gaussian.md) |
| Name also occurs in | `bt_sampler_program()`, `src/normal_sweep.h`, `src/reduced-sampler.cpp` |

## Model and estimand of the Gaussian sampler

Condition on the graph nodes outside the declaration. With Gaussian or augmented
rows, use the integrated likelihood of [`bt_gaussian()`](bt_gaussian.md) or [`bt_latent_gaussian()`](bt_latent_gaussian.md)
times the declared joint prior of the coefficients, variances, indicators and any
shape. With several predictors use the conditional row likelihood of [`bt_rows()`](bt_rows.md).
The target is the joint posterior, including the gate probabilities.

## Derivation

1. Bind each coefficient, covariance row and gate to one owner. [`.sampler_budget()`](dot-sampler_budget.md)
   records the prior in log amounts. [`.sampler_normal()`](dot-sampler_normal.md) supplies the conditionally
   Gaussian coordinates and [`.sampler_direct()`](dot-sampler_direct.md) the remaining direct priors.
2. With one latent sweep and no joint gate weights, redistribution or internal
   correlation update, [`.sampler_components()`](dot-sampler_components.md) can assign one random half to
   [`component_step()`](bt__ReducedSampler__component_step.md). Otherwise the ordinary updates keep ownership.
3. For an ungated Bernoulli model with a direct normal intercept and one random
   intercept, require scalar directional maps for every fixed unit and no separate
   scales or direct coefficients. [`joint_coefficients()`](bt__ReducedSampler__joint_coefficients.md) then has one inverse length
   map per coefficient.
4. [`ReducedSampler::update()`](bt__ReducedSampler__update.md) restores graph coordinates after
   the sweep. Its working proposal runs the forward or reverse sequence with equal
   probability before correcting the likelihood.

## What must not change

Preserve the joint gate law, factor maps and scale units. The latent update uses the
augmentation described by [`bt_latent_gaussian()`](bt_latent_gaussian.md).

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
`maths/checks/variance-components.py` and
`tests/testthat/test-variance-components.R`.
