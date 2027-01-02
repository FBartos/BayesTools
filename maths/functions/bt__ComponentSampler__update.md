<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Marginal variance component updates

Alternate original parameters and log leaf variances in a fully integrated
model.

| | |
| --- | --- |
| Function | `bt::ComponentSampler::update()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | [`bt::tree_position()`](bt__tree_position.md) |
| Referred to by | none |
| Name also occurs in | `bt_gaussian_ordinate()`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_average.h`, `src/gaussian_joint.h`, `src/jags-console.cpp`, `src/jags-target.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of marginal variance component updates

The target is the graph conditional of the nonnegative root and shares,
including the likelihood with all random effects integrated out.

## Derivation

1. On one sweep slice the original SD and share coordinates in their declared
   supports using `logFullConditional()`.
2. On the other sweep vary each log leaf variance by `step`. Add
   [`tree_position()`](bt__tree_position.md) and `step` to the full conditional. This is the change
   of measure up to a fixed constant.
3. Keep the last accepted graph. When the inverse tree is unavailable, skip
   this direction and retain the original coordinate updates.

## What must not change

Near a split boundary the direct updates still apply. The log leaf proposal
region does not define the prior support.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R` and
`maths/checks/effect-identities.py`
