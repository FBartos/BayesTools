<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Paired correction for an additional Metropolis move

Test a shift or change of scale outside the corrected sweep.

| | |
| --- | --- |
| Function | `bt::Kernel::exchange_move()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::Kernel::rescale()`](bt__Kernel__rescale.md), [`bt::eval_likelihood()`](bt__eval_likelihood.md) |
| Referred to by | [`bt::Kernel::likelihood_move()`](bt__Kernel__likelihood_move.md), [`bt::Kernel::rescale()`](bt__Kernel__rescale.md) |
| Name also occurs in | `src/samplers.cpp` |

## Model and estimand of the extra move

For target $`p(x)L(x)`$ compare a proposed `y` with `x`. Let
$`T`$ be the surrogate likelihood and $`D`$ the paired log
correction of [`eval_likelihood()`](bt__eval_likelihood.md). The proposal here is either prior
reversible or a symmetric auxiliary step with a change of variables.

## Derivation

1. Save `before` and the child parents. Set the graph to `y` and
   evaluate `after` with one new direction coin. The log likelihood
   contribution is $`\log T(y)-\log T(x)+D`$. The surrogate terms
   cancel, leaving the full likelihood and auxiliary density ratios.
2. For a prior-reversible step the prior cancels the reverse proposal
   ratio. Otherwise add the log prior difference and `jacobian` of the
   transformation paired with its inverse in [`Kernel::rescale()`](bt__Kernel__rescale.md).
3. Accept with probability $`\min(1,\exp(\mathrm{change}))`$.
   Restore `x` on rejection. No exact log density has been cached.

## What must not change

This proposal did not run a surrogate sweep. Omitting `after` minus
`before` would therefore remove part of its likelihood ratio.

## Decisions

None recorded

## Checks

* `tests/testthat/test-generic-samplers.R`
* `tests/testthat/test-cpp20-abi-codec.R`
* `maths/checks/sampler-maps.py`
