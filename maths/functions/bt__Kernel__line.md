<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Stepping out and shrinking on a line

Draw along a fixed `direction` in a scalar or block conditional.

| | |
| --- | --- |
| Function | `bt::Kernel::line()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::eval_full_conditional()`](bt__eval_full_conditional.md) |
| Referred to by | [`bt::Kernel::gaussian()`](bt__Kernel__gaussian.md), [`bt::Kernel::rescale()`](bt__Kernel__rescale.md), [`bt::Kernel::sweep()`](bt__Kernel__sweep.md), [`bt::Kernel::tangent_dir_to_step()`](bt__Kernel__tangent_dir_to_step.md) |
| Name also occurs in | `.bt_boundary_guides()`, `.bt_build_gg_layers()`, `.bt_layer_x_extent()`, `.bt_prepare_overlay_layers()`, `.bt_render_base()`, `.further_peaks()`, `bt_prepare_plot.bt_law()`, `bt_resolve_layout()`, `bt_total_budget_plan()`, `combine_plots()`, `print.bt_table()`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian_joint.h`, `src/mode-jumps.cpp`, `src/polya_gamma.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the line slice

On $`x+t d`$ let $`f(t)`$ be the conditional density from
[`eval_full_conditional()`](bt__eval_full_conditional.md) or the supplied `collapsed` score, zero outside
the intersection of the coordinate supports. The length factor
$`\|d\|`$ is constant. The augmented target is uniform under this curve.

## Derivation

1. Intersect the coordinate bounds in `left` and `right`, allowing either
   sign of $`d_j`$. Subtracting a unit exponential from `current`
   gives the log of a uniform height below $`f(0)`$.
2. Align a unit bracket at random and split 31 extra steps uniformly
   between `a` and `b`. Step out until below the height or out of steps.
   From an accepted point the same grid is obtained by translating the
   offset modulo one and transferring the crossed steps between the
   two budgets. This pairing has unit Jacobian and equal probability.
3. Draw uniformly inside the clipped bracket. Each rejected point cuts
   off the side away from zero. It must also lie beyond the eventual
   accepted point on that side. The reverse path can therefore use the
   same rejected points, brackets and densities. This gives reversibility
   on the slice and hence for the marginal conditional.

## What must not change

A single-node view can omit only terms constant along the line.
Do not reflect, clip or project a trial back into the target support.

## Decisions

None recorded

## Checks

* `tests/testthat/test-generic-samplers.R`
* `RoBMA/tests/testthat/test-corrected-sampler.R`
