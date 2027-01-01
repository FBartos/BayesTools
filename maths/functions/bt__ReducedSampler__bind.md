<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Reduced likelihood coefficients

| | |
| --- | --- |
| Function | `bt::ReducedSampler::bind()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::reduced::quadratic()`](bt__reduced__quadratic.md) |
| Referred to by | none |
| Name also occurs in | `.bridge_inspect_declared_state()`, `.bridge_product_estimate()`, `.variance_law()`, `src/jags-target.cpp`, `src/reduced-sampler.cpp` |

## Model and estimand of reduced likelihood coefficients

With the group innovations integrated out, the Gaussian log likelihood depends on
physical coefficients $`\beta`$ through $`-(\beta^\top P\beta-2\beta^\top h+C)/(2s^2)`$.

## Derivation

1. Use [`quadratic()`](bt__reduced__quadratic.md) to unpack `P`, `h` and `C` in design coordinates. Retain the
   log determinant in the final entry.

## What must not change

A change of loadings requires a fresh reduction.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
