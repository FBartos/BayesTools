<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Graph coordinates of linked coefficients

| | |
| --- | --- |
| Function | `.sampler_linked()` in [R/gaussian-sampler.R](../../R/gaussian-sampler.R) |
| Refers to | [`bt::ReducedSampler::coefficient_density()`](bt__ReducedSampler__coefficient_density.md) |
| Referred to by | none |
| Name also occurs in | `bt_gaussian_sampler()` |

## Model and estimand of graph coordinates of linked coefficients

In a separate predictor a coefficient can be a link of one ungated scalar whose
prior is specified on the original scale.

## Derivation

1. If the graph already stores log odds, use the identity. For a log power use the
   exponent as multiplier. Otherwise retain the declared link on a direct node.
2. Record the design column and primitive position for [`coefficient_density()`](bt__ReducedSampler__coefficient_density.md) and
   the inverse map.

## What must not change

Do not transform a logit primitive a second time.

## Decisions

None recorded

## Checks

`tests/testthat/test-rows.R` and `tests/testthat/test-maths-row-gates.R`.
