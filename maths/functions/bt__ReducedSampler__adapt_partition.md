<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Poisson shares during adaptation

| | |
| --- | --- |
| Function | `bt::ReducedSampler::adapt_partition()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::gate_steps()`](bt__ReducedSampler__gate_steps.md), [`bt::ReducedSampler::random_steps()`](bt__ReducedSampler__random_steps.md) |
| Referred to by | [`bt::ReducedSampler::update_components()`](bt__ReducedSampler__update_components.md) |
| Name also occurs in | `src/reduced-sampler.cpp` |

## Model and estimand of Poisson shares during adaptation

Given the augmented Gaussian rows, the shared variance and the other graph
coordinates, the nested intercepts have a uniform Dirichlet partition, with
compulsory or independent fair indicators. Preserve their conditional posterior
while the ordinary [`random_steps()`](bt__ReducedSampler__random_steps.md) update owns the total.

## Derivation

1. With $`m`$ components the independent `sticks` have laws
   $`B_j\sim\mathrm{Beta}(1,m-j)`$. Each is a direct graph coordinate. Slice its
   full conditional on the open unit interval using `logFullConditional`. No change
   of variable is needed.
2. At each `gate` evaluate both graph states. [`gate_steps()`](bt__ReducedSampler__gate_steps.md) combines the graph
   prior and the integrated likelihood, so the odds equal the ratio of the two
   conditional masses.
3. Each scalar kernel satisfies conditional balance. Their ordered composition
   preserves the target and is used only before the Gaussian update, outside its
   Metropolis proposal.

## What must not change

The sticks and gates need their own updates until the joint step takes over. The
schedule depends only on the family, structure and adaptation phase.

## Decisions

None recorded

## Checks

`maths/checks/variance-components.py` and
`tests/testthat/test-variance-components.R`.
