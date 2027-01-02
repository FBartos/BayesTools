<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Ordered threshold conditionals

| | |
| --- | --- |
| Function | `bt::ReducedSampler::threshold_steps()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `src/reduced-sampler.cpp`, `src/row_updates.h` |

## Model and estimand of ordered threshold conditionals

Given the other regression parameters, a cumulative link uses differences between
ordered thresholds and `eta`. Preserve the threshold priors, normal innovation law
and observed category likelihood.

## Derivation

1. Slice each coordinate at fixed others using the full likelihood, then slice a
   common translation `shift` against the product of priors and shifted likelihood.
2. When a group spans the intercept, translate its contribution and all thresholds
   by the same amount. The likelihood cancels. `effects->innovations` computes the
   required innovations, whose log density adds minus half their squared norm.
3. Both translations have unit Jacobian. Write the new innovations and predictor
   with the thresholds.

## What must not change

Only an intercept direction spanned by the term can absorb a constant shift.

## Decisions

None recorded

## Checks

`tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
