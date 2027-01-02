<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Direction of the auxiliary correction

Prepare the paired calls in [`eval_likelihood()`](bt__eval_likelihood.md) after choosing a proposal.

| | |
| --- | --- |
| Function | `bt::ExchangeStep::finish()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::eval_likelihood()`](bt__eval_likelihood.md) |
| Referred to by | [`bt::eval_likelihood()`](bt__eval_likelihood.md) |
| Name also occurs in | `src/bt_covariance_factors.h`, `src/deleted_rows.h`, `src/gaussian-nodes.cpp`, `src/latent_rows.h`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the direction mixture

Conditional on both endpoints, pair each auxiliary simulation law with
its reverse in the opposite direction. Their joint proposal includes
the direction probability.

## Derivation

1. Draw `reverse` with probability one half from `chain_rng`.
2. Share it across all children. Exchanging endpoints and flipping the
   coin preserves its mass, so its log probability ratio is zero.

## What must not change

Do not sample the direction while searching for the proposal or choose
it using an acceptance ratio.

## Decisions

None recorded

## Checks

* `RoBMA/tests/testthat/test-selection-exchange.R`
* `RoBMA/tests/testthat/test-corrected-sampler.R`
* `maths/checks/sampler-maps.py`
