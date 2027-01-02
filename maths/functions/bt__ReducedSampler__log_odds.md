<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional gate odds

| | |
| --- | --- |
| Function | `bt::ReducedSampler::log_odds()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian_joint.h`, `src/jags-console.cpp`, `src/normal-sweep.cpp`, `src/reduced-sampler.cpp` |

## Model and estimand of conditional gate odds

At fixed values of all other indicators, recover prior log odds from the declared
model weights or independent Bernoulli probabilities.

## Derivation

1. Omit the changing bit when forming the table index. Divide the mass one stride
   above that index by the mass at the index and take logs.
2. Use the stored odds for independent indicators. A forbidden state has zero mass.

## What must not change

Index the joint table by the other current gates, including prior moves in this
sweep.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
