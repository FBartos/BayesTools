<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Observed likelihood of a private JAGS graph

Supplies the observed likelihood to [`.bridge_log_target()`](dot-bridge_log_target.md) through
[`bt_jags_target()`](bt_jags_target.md) for ungated models without mixtures and through
`.jags_physical_target()` for gated or mixture models.

| | |
| --- | --- |
| Function | `Likelihood::evaluate()` in [src/jags-target.cpp](../../src/jags-target.cpp) |
| Refers to | [`.bridge_log_target()`](dot-bridge_log_target.md), [`bt_jags_target()`](bt_jags_target.md) |
| Referred to by | [`.bridge_log_target()`](dot-bridge_log_target.md) |
| Name also occurs in | `.smooth_bind()`, `.transform_bind()`, `.transform_values()`, `bt_averaged_loglik()`, `bt_covariance_at()`, `bt_gaussian_inclusion()`, `bt_gaussian_ordinate()`, `bt_group_loglik()`, `bt_hypothesis()`, `bt_linear_probability()`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/jags-target.cpp`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_nodes.h`, `src/samplers.cpp` |

## Model and estimand of the replayed log likelihood

For fixed data and supplied free values $`\theta`$, let $`O`$ contain
the fully observed stochastic nodes. Each has a conditional density or
mass $`p_j`$ given its graph parents. The requested score is

```math
\ell(\theta)=\log\prod_{j\in O}p_j(y_j\mid\mathrm{pa}_j(y,\theta)).
```

## Derivation

1. Bind each declared free continuous scalar to one input column.
   Reject undeclared latent nodes and partially observed nodes.
   `bind_updates()` orders the deterministic ancestors of the observed
   factors. Set all parameters from row $`i`$ first.
2. Recompute these ancestors and sum `PDF_FULL` over `observations`.
   For example a normal observation of precision $`\tau`$ contributes
   $`[\log\tau-\log(2\pi)-\tau(y-\mu)^2]/2`$.

## What must not change

Count a multivariate observation once. Keep constants from the observation
encoding. Exclude all free-node densities, including temporary input priors.

## Decisions

None recorded

## Checks

* `tests/testthat/test-jags-target.R`
* `tests/testthat/test-bridge.R`
