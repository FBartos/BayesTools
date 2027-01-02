<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Freezing the working proposals

| | |
| --- | --- |
| Function | `bt::ReducedSampler::adaptOff()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::latent_update()`](bt__ReducedSampler__latent_update.md) |
| Referred to by | none |
| Name also occurs in | `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/jags-console.cpp`, `src/joint_gates.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/samplers.cpp` |

## Model and estimand of freezing the working proposals

At the end of adaptation, fix the mixture of the augmented and corrected moves in
[`ReducedSampler::latent_update()`](bt__ReducedSampler__latent_update.md) for each chain.

## Derivation

1. Finish the row and predictor caches. Use the last surrogate window if it has at
   least twenty draws and is at least as long as its predecessor.
2. Set `probability` to `rate` divided by `rate` plus `information`. Each kernel
   preserves the same posterior under the declared augmentation, so fixed mixture
   weights need no additional ratio.

## What must not change

Do not fit a new working quadratic to retained draws.

## Decisions

None recorded

## Checks

`tests/testthat/test-latent-sampler.R` and `tests/testthat/test-latent-rows.R`.
