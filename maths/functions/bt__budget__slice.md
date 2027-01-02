<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Slice update on a line

Uses a finite stepping-out interval and shrinkage (Neal, 2003).

| | |
| --- | --- |
| Function | `bt::budget::slice()` in [src/budget_sweep.h](../../src/budget_sweep.h) |
| Refers to | none |
| Referred to by | [`bt::ReducedSampler::correlation_slice()`](bt__ReducedSampler__correlation_slice.md), [`bt::ReducedSampler::scale()`](bt__ReducedSampler__scale.md), [`bt::ShapeStep::draw()`](bt__ShapeStep__draw.md), [`bt::budget::independent()`](bt__budget__independent.md), [`bt::budget::rescale()`](bt__budget__rescale.md), [`bt_budget_chain()`](bt_budget_chain.md) |
| Name also occurs in | `.structured_side()`, `src/bt_sampler_plan.h`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/latent_shape.h`, `src/normal_sweep.h`, `src/orbit.h`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of a scalar slice

Given the remaining coordinates, preserve the density proportional to
$`e^{D(x)}`$ in the chosen coordinate, where `density` returns $`D`$
including any change of variables.

## Derivation

1. `level` is $`D(x)-E`$ for a unit exponential $`E`$. Thus the
   height is uniform between zero and $`e^{D(x)}`$. The joint density
   below the curve is constant, so a reversible move on the slice suffices.
2. Put `x` uniformly in a cell of length `width`. Divide 199 further
   cells uniformly between left and right. Expand to the first outside
   endpoints or these limits. From another point in the resulting interval
   on the slice, the same grid and limits have the same probability.
   All crossed internal grid points lie on the slice.
3. Draw uniformly inside the bracket. A rejected point shrinks its side
   without separating the start and eventual accepted point. Replaying
   the same rejections from that point thus gives the same density.
   Exhaustion adds only a probability of staying put.

## What must not change

Use the random offset and random division of steps. Keep the width fixed
for the forward and reverse moves.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gaussian-sampler.R`
* `tests/testthat/test-r2-sampler.R`
