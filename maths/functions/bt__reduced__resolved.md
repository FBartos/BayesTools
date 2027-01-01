<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Remaining coefficient precision

| | |
| --- | --- |
| Function | `bt::reduced::resolved()` in [src/gaussian_reduced.h](../../src/gaussian_reduced.h) |
| Refers to | [`bt::ReducedSampler::integrated()`](bt__ReducedSampler__integrated.md), [`bt::reduced::NestedIntercepts::Score::eliminate()`](bt__reduced__NestedIntercepts__Score__eliminate.md) |
| Referred to by | [`bt::ReducedSampler::integrated()`](bt__ReducedSampler__integrated.md), [`bt::reduced::NestedIntercepts::Score::eliminate()`](bt__reduced__NestedIntercepts__Score__eliminate.md) |
| Name also occurs in | `bt_draw_plot.bt_plot_spec()`, `bt_program_law()`, `bt_resolve_layout()`, `print.bt_plot_spec()`, `src/bt_sampler_plan.h`, `src/gaussian_reduced.h`, `src/nested_intercepts.h`, `src/reduced-sampler.cpp` |

## Model and estimand of the remaining coefficient precision

For a Gaussian likelihood at fixed loadings, compare the diagonal of
the reduced precision in `state` with that of the original Gram matrix
`d.G`, or the identity for an orthonormal design.

## Derivation

1. Integrating a normal random effect subtracts a positive semidefinite
   matrix from the original precision. The diagonal entries of the
   difference can lose precision by subtraction.
2. Visit the diagonal in packed order. A value below
   `kPrecisionFraction` times its original value fails the trial check
   in [`ReducedSampler::integrated()`](bt__ReducedSampler__integrated.md).

## What must not change

Leave the entries untouched. [`NestedIntercepts::Score::eliminate()`](bt__reduced__NestedIntercepts__Score__eliminate.md)
uses the same fraction along each path through its Gaussian messages.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-reduced.R` and `maths/checks/variance-components.py`.
