<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Standardized Gaussian score

| | |
| --- | --- |
| Function | `bt::ReducedSampler::rescale()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/reduced-sampler.cpp`, `src/samplers.cpp` |

## Model and estimand of standardized Gaussian score

For residual SD $`s`$, write $`e=\beta/s`$ in the integrated Gaussian
likelihood.

## Derivation

1. Substitution leaves precision `P` unchanged and divides the physical linear score
   `h` by `sd` to form `g`.

## What must not change

Start each rescaling from the physical score.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
