<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Random variance slices

| | |
| --- | --- |
| Function | `bt::ReducedSampler::random_steps()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::budget::conditional()`](bt__budget__conditional.md) |
| Referred to by | [`bt::ReducedSampler::adapt_partition()`](bt__ReducedSampler__adapt_partition.md), [`bt::ReducedSampler::random_parts()`](bt__ReducedSampler__random_parts.md), [`bt::ReducedSampler::update_components()`](bt__ReducedSampler__update_components.md) |
| Name also occurs in | `src/reduced-sampler.cpp`, `src/row_updates.h` |

## Model and estimand of random variance slices

At fixed gates, coefficients and correlation directions, update log SDs of random
halves and separately declared scales under the supplied likelihood or effect
density.

## Derivation

1. For log SD `y`, a trial `at` multiplies the assigned loading rows by
   $`\exp(\mathrm{at}-y)`$. Slice against the likelihood times the appropriate
   [`budget::conditional()`](bt__budget__conditional.md) or transformed primitive prior.
2. Skip amounts owned by the active component update and normal cells. Draw unused
   separate scales from their prior. The reversed sweep visits the same coordinates
   in the opposite order.
3. At fixed effects or innovations commit each change immediately. For integrated
   effects rebuild the quadratic once at the end.

## What must not change

Do not multiply an entire covariance factor when the SD owns just one row.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
