<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Coordinates of a shared g prior

Maps the innovations of [`prior_g()`](prior_g.md) to the active coefficients.

| | |
| --- | --- |
| Function | `bt::normal::whiten()` in [src/normal_sweep.h](../../src/normal_sweep.h) |
| Refers to | [`bt::normal::Sweep::run()`](bt__normal__Sweep__run.md), [`prior_g()`](prior_g.md) |
| Referred to by | none |
| Name also occurs in | `src/effect-moves.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/samplers.cpp` |

## Model and estimand of the active Gram factor

Given active columns $`S`$, the centered coefficients `out` in units
of their scale must have precision $`G_{SS}`$. Inactive outputs are
zero. The input `z` on $`S`$ is standard multivariate normal.

## Derivation

1. Use the map and Jacobian of [`prior_g()`](prior_g.md) with the scale applied by
   the caller. The native lower factor $`L`$ of $`G_{SS}`$ is the
   transpose of its upper factor. Thus `backward` solves
   $`L^\top x=z_S`$ and `color` multiplies by $`L^\top`$.
2. Scatter into original order. Both maps use exact zeros as padding.
   An active continuous coordinate is nonzero almost surely.

## What must not change

Restrict the precision before inversion. The padding convention is local
to this transform. [`Sweep::run()`](bt__normal__Sweep__run.md) takes inclusion from the unit flags.

## Decisions

None recorded

## Checks

* `tests/testthat/test-shared-g.R`
