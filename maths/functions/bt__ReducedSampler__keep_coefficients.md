<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Physical coefficients across residual scales

| | |
| --- | --- |
| Function | `bt::ReducedSampler::keep_coefficients()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of physical coefficients across residual scales

For physical coefficients $`\beta=s e`$, translate the state from the old residual
SD to the new `sd` at constant $`\beta`$.

## Derivation

1. Scale `e` and active `delta` by the old to new SD ratio. Multiply the
   corresponding directional variances by its square.
2. Restore normal innovations or centered coordinates according to the column
   parametrization, then set the new SD.

## What must not change

Only open directional units have their lengths fixed by these physical coefficients.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
