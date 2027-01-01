<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Schedule for the random variance

| | |
| --- | --- |
| Function | `bt::ReducedSampler::update_components()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::adapt_partition()`](bt__ReducedSampler__adapt_partition.md), [`bt::ReducedSampler::component_step()`](bt__ReducedSampler__component_step.md), [`bt::ReducedSampler::random_steps()`](bt__ReducedSampler__random_steps.md), [`bt_gaussian_sampler()`](bt_gaussian_sampler.md) |
| Referred to by | none |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of schedule for the random variance

Condition on the sampler declaration and the phase of a run of
[`bt_gaussian_sampler()`](bt_gaussian_sampler.md). For nested Poisson intercepts both updates target the same
allocation given the augmented rows.

## Derivation

1. During adaptation [`random_steps()`](bt__ReducedSampler__random_steps.md) moves the shared amount and
   [`adapt_partition()`](bt__ReducedSampler__adapt_partition.md) moves the relative shares and gates.
2. After `adaptOff()`, including when adaptation has length zero, [`component_step()`](bt__ReducedSampler__component_step.md)
   moves the separate amounts. Use it throughout for other component declarations.

## What must not change

The same choice must govern the forward and backward proposals. Do not select a
kernel from the observed counts or current variances.

## Decisions

None recorded

## Checks

`maths/checks/variance-components.py` and
`tests/testthat/test-variance-components.R`.
