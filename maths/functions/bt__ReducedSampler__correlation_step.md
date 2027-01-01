<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Correlation at fixed marginal scales

| | |
| --- | --- |
| Function | `bt::ReducedSampler::correlation_step()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::Factor::evaluate()`](bt__ReducedSampler__Factor__evaluate.md), [`bt::ReducedSampler::Factor::scale()`](bt__ReducedSampler__Factor__scale.md) |
| Referred to by | [`bt::ReducedSampler::correlation()`](bt__ReducedSampler__correlation.md) |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of correlation at fixed marginal scales

Hold relative SDs and the other covariance coordinates fixed. Target the primitive
correlation prior times the likelihood supplied in `Loaded`.

## Derivation

1. Zero marginal scales remove the whole term, so draw from the prior. For a
   diagonal factor a prior proposal retained only if still diagonal is reversible
   within the equal-likelihood set.
2. Slice the primitive using [`Factor::evaluate()`](bt__ReducedSampler__Factor__evaluate.md) and [`Factor::scale()`](bt__ReducedSampler__Factor__scale.md) at the
   original row norms. Commit the accepted factor and refresh the likelihood.

## What must not change

Follow the diagonal proposal by the ordinary slice from every state with active
scales.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
