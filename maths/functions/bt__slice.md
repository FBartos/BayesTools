<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Slice update along one coordinate

Draw a new point using a randomly positioned interval.

| | |
| --- | --- |
| Function | `bt::slice()` in [src/effect-moves.cpp](../../src/effect-moves.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.structured_side()`, `src/bt_sampler_plan.h`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/latent_shape.h`, `src/normal_sweep.h`, `src/orbit.h`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of slice update along one coordinate

For log density `density` on a line and current position `x`, augment with a
height uniform below the density. Conditional on the height the target is
uniform on the slice.

## Derivation

1. Subtract an exponential draw of mean one from the current log density
   `start` to obtain the log height.
2. Place `x` uniformly in an interval of the chosen width. Split 31 possible
   expansions uniformly between the two ends and step out while the endpoints
   are in the slice.
3. Draw uniformly in the bracket and shrink a rejected side towards `x`. An
   accepted point has the same bracket and shrink path probabilities in
   reverse. An invalid starting score or exhausted search leaves `x` unchanged.

## What must not change

Reserve the old point while shrinking. Adapt widths only during adaptation.

## Decisions

None recorded

## Checks

`tests/testthat/test-effect-moves.R` and `maths/checks/effect-identities.py`
