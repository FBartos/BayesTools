<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Log scale prior

| | |
| --- | --- |
| Function | `bt::ReducedSampler::log_density()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | [`bt::ReducedSampler::positive_steps()`](bt__ReducedSampler__positive_steps.md) |
| Name also occurs in | `.odds_law()`, `.ordinate_integrate()`, `.pair_factor()`, `.variance_law()`, `bt_ordinate()`, `src/deleted_rows.h`, `src/gaussian-nodes.cpp`, `src/gaussian_reduced.h`, `src/latent_rows.h`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_families.h`, `src/row_nodes.h`, `src/row_updates.h` |

## Model and estimand of log scale prior

A positive node $`x`$ has a graph prior. The sampling coordinate is `at`
$`=p\log x`$ for nonzero `power` $`p`$.

## Derivation

1. Invert with $`x=e^{\mathrm{at}/p}`$. The absolute derivative is $`x/|p|`$, so
   add `at/power` to the log prior up to a constant.

## What must not change

A reciprocal scale has a negative power. Use its signed exponent in the inverse.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
