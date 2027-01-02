<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Correlation factor at a trial coordinate

| | |
| --- | --- |
| Function | `bt::ReducedSampler::Factor::evaluate()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | [`bt::ReducedSampler::correlation_step()`](bt__ReducedSampler__correlation_step.md) |
| Name also occurs in | `.smooth_bind()`, `.transform_bind()`, `.transform_values()`, `bt_averaged_loglik()`, `bt_covariance_at()`, `bt_gaussian_inclusion()`, `bt_gaussian_ordinate()`, `bt_group_loglik()`, `bt_hypothesis()`, `bt_linear_probability()`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/jags-target.cpp`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_nodes.h`, `src/samplers.cpp` |

## Model and estimand of correlation factor at a trial coordinate

At a candidate primitive correlation, recover unit row directions for the graph
covariance conditional on all other primitives.

## Derivation

1. Update deterministic descendants on the path from the node, read the loading
   factor and divide each nonzero row by its norm. Return the prior density on the
   original node in logs.

## What must not change

Keep zero rows zero. The graph provides the correlation transform.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
