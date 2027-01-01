<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Likelihood check for a prior-reversible move

Correct a proposed translation or rescaling of the current group.

| | |
| --- | --- |
| Function | `bt::Kernel::likelihood_move()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::Kernel::exchange_move()`](bt__Kernel__exchange_move.md) |
| Referred to by | [`bt::Kernel::rescale()`](bt__Kernel__rescale.md), [`bt::Kernel::shift_intercept()`](bt__Kernel__shift_intercept.md) |
| Name also occurs in | `src/samplers.cpp` |

## Model and estimand of the likelihood-only ratio

For prior $`p`$ and likelihood $`L`$, assume
$`p(x)q(x,dy)=p(y)q(y,dx)`$ in the current conditional graph.

## Derivation

1. Multiply both proposal flows by the corresponding likelihood.
   Their ratio is $`L(y)/L(x)`$. Use [`Kernel::exchange_move()`](bt__Kernel__exchange_move.md) for
   paired auxiliary proposals and invalidate `known_lp`.
2. Otherwise compute the log likelihood difference, subtracting the
   current log prior from any known full conditional. Cache the full
   score of the accepted state or restore the original state.

## What must not change

Prior reversibility alone does not establish equality of likelihoods.
Retain the check even on a working predictor ridge.

## Decisions

None recorded

## Checks

* `tests/testthat/test-generic-samplers.R`
* `tests/testthat/test-cpp20-abi-codec.R`
* `maths/checks/sampler-maps.py`
