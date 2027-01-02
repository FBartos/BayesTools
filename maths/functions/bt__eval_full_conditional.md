<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Full conditional used in a proposal

Combine graph priors with [`eval_likelihood()`](bt__eval_likelihood.md) for slice and finite steps.

| | |
| --- | --- |
| Function | `bt::eval_full_conditional()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::eval_likelihood()`](bt__eval_likelihood.md) |
| Referred to by | [`bt::Kernel::line()`](bt__Kernel__line.md) |
| Name also occurs in | `src/samplers.cpp` |

## Model and estimand of the conditional log score

Given the rest of the graph, let $`p(x)`$ be the joint prior factors
in the view and $`T(x)`$ its exact or surrogate likelihood.

## Derivation

1. Add `lp` and `ll` to obtain $`\log p(x)+\log T(x)`$ up to a
   constant independent of the group.
2. Without a hook or grid the graph supplies the full conditional directly.

## What must not change

Change only the registered likelihood contributions. Keep every prior
factor, including priors of dormant parameters.

## Decisions

None recorded

## Checks

* `tests/testthat/test-generic-samplers.R`
* `RoBMA/tests/testthat/test-corrected-sampler.R`
