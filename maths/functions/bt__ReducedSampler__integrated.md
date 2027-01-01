<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Integrated loading likelihood

| | |
| --- | --- |
| Function | `bt::ReducedSampler::integrated()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::reduced::resolved()`](bt__reduced__resolved.md) |
| Referred to by | [`bt::ReducedSampler::component_step()`](bt__ReducedSampler__component_step.md), [`bt::ReducedSampler::random_parts()`](bt__ReducedSampler__random_parts.md), [`bt::reduced::resolved()`](bt__reduced__resolved.md) |
| Name also occurs in | `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/nested_intercepts.h`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row_updates.h` |

## Model and estimand of integrated loading likelihood

With physical coefficients and residual SD fixed, score the Gaussian likelihood at
changed relative loadings after integrating the standard normal group innovations.

## Derivation

1. Reduce the plan at the trial factor and evaluate `reduced::log_density()` with
   the same physical coefficients.
2. For a bounded scale trial, [`resolved()`](bt__reduced__resolved.md) compares the remaining diagonal
   precisions with their original values. Reject an unresolved changed factor by
   returning minus infinity. Keep the starting value evaluable.
3. After acceptance, rebuild the quadratic and its standardized score.

## What must not change

This is a numerical rejection. It does not repair a covariance or define a new
prior, and the start exemption limits the balance argument at unresolved states.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
