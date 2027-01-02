<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint update of Gaussian mixture branches

Composes the ordinary sampler with a conditional Gaussian sweep.

| | |
| --- | --- |
| Function | `bt::GaussianAverage::update()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | [`bt::GaussianAverage::cells()`](bt__GaussianAverage__cells.md), [`bt::GaussianAverage::propose()`](bt__GaussianAverage__propose.md), [`bt::GaussianAverage::scales()`](bt__GaussianAverage__scales.md) |
| Referred to by | none |
| Name also occurs in | `bt_gaussian_ordinate()`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_average.h`, `src/gaussian_joint.h`, `src/jags-console.cpp`, `src/jags-target.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the mixture transition

Target the full mixture posterior. Conditional on membership in labels
1, 8 and 9, use independent fair location and variance gates, Gaussian
slabs, a half-normal SD and one half-Cauchy slope in each regression
for bias. Other labels keep their graph updates.

## Derivation

1. Run `base` and, for split intercepts, [`GaussianAverage::propose()`](bt__GaussianAverage__propose.md).
   Stop the Gaussian sweep on selection labels.
2. A half-Cauchy of inverse squared scale `a` mixes positive normals
   of precision $`\lambda=a u`$ over $`u\sim\chi^2_1`$. For an active
   slope $`s`$, multiplying by the normal kernel gives an exponential
   of rate $`(1+a s^2)/2`$. For an absent slope draw `u` from its prior.
3. With more than five gates choose three uniformly without replacement
   and hold the others. Enumerate the free patterns and variance masks
   using [`GaussianAverage::cells()`](bt__GaussianAverage__cells.md). Draw a cell and its coefficients.
4. Discard the mixing precisions. Update [`scales()`](bt__GaussianAverage__scales.md) and then `restore()`.
   The final draw restores the conditional law of every eliminated effect.

## What must not change

Keep subset selection independent of the current gates. No graph update may intervene before restoration.

## Decisions

None recorded

## Checks

RoBMA's `tests/testthat/test-gaussian-average.R` checks a shared factor in a six-switch draw.
