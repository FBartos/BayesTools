<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Declaring transitions on a fitted graph

Bind sampling groups and their optional likelihood corrections to [`bt_model()`](bt_model.md).

| | |
| --- | --- |
| Function | `bt_sampler_program()` in [R/sampler-program.R](../../R/sampler-program.R) |
| Refers to | [`bt::Kernel::update()`](bt__Kernel__update.md), [`bt::eval_likelihood()`](bt__eval_likelihood.md), [`bt_model()`](bt_model.md) |
| Referred to by | none |
| Name also occurs in | `.bind_samplers()` |

## Model and estimand of the sampler declaration

Conditional on all other graph nodes, the target for a group is its
prior density times the likelihoods of its stochastic children. The
declaration specifies a transition on these nodes, including any
indicators and auxiliary prior coordinates.

## Derivation

1. Match the ordered `nodes` to `sites` and encode each group's roles,
   support and gate levels. Working designs describe proposals.
2. With `coarse` set, the domain may replace a likelihood contribution
   during a reversible proposal. [`Kernel::update()`](bt__Kernel__update.md) corrects the ratio
   at its two endpoints. Request `exchange` only with such a proposal.
3. [`eval_likelihood()`](bt__eval_likelihood.md) asks the domain for a paired correction when
   requested. Otherwise the full graph provides the final scores.

## What must not change

Keep the same nodes, priors and observations. A sampler declaration
cannot change the model graph.

## Decisions

None recorded

## Checks

* `tests/testthat/test-generic-samplers.R`
* `tests/testthat/test-cpp20-abi-codec.R`
