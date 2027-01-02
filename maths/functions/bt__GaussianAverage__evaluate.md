<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Density correction for the sampled component

Evaluates both directions of [`GaussianAverage::propose()`](bt__GaussianAverage__propose.md).

| | |
| --- | --- |
| Function | `bt::GaussianAverage::evaluate()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | [`bt::GaussianAverage::propose()`](bt__GaussianAverage__propose.md) |
| Referred to by | [`bt::GaussianAverage::propose()`](bt__GaussianAverage__propose.md) |
| Name also occurs in | `.smooth_bind()`, `.transform_bind()`, `.transform_values()`, `bt_averaged_loglik()`, `bt_covariance_at()`, `bt_gaussian_inclusion()`, `bt_gaussian_ordinate()`, `bt_group_loglik()`, `bt_hypothesis()`, `bt_linear_probability()`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/jags-target.cpp`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_nodes.h`, `src/samplers.cpp` |

## Model and estimand of the component proposal density

At fixed effective SD, propose a share and standardized effects `z`.
The target contains the full graph likelihood, the half-normal SD prior
and independent standard normal effects. Return log target minus log
proposal including the SD transformation, up to a common constant.

## Derivation

1. Start with $`\log\tau-\mathrm{prior}[D]\tau^2/2`$. When the
   gate is off the innovation proposal is its prior.
2. Otherwise read means `m` at zero innovations. With loading `a`,
   Gaussian rows give $`h=1+a^2\sum P_i`$, $`q=a\sum P_i(y_i-m_i)`$ per group.
3. For selection, the normalizing mass is
   $`Z=w_6+\sum_l(w_l-w_{l+1})\Phi(t_l)`$ using the signed standardized
   distance `t` to each cut. At $`z_0=q/h`$, `grad` and `curv` are
   the first two derivatives of $`\log Z`$ in the innovation.
   Subtracting its Taylor expansion adds `curv` to `h` and
   $`\mathrm{curv}\,z_0-\mathrm{grad}`$ to `q`.
4. Draw or evaluate $`N(q/h,1/h)`$. The prior minus proposal log density
   adds $`[h(z-q/h)^2-\log h-z^2]/2`$. Add the exact graph log likelihood.

## What must not change

Rebuild the proposal at both ends using zero innovations. Curvature affects the proposal only.

## Decisions

None recorded

## Checks

`maths/checks/gaussian-average.py` and RoBMA's `tests/testthat/test-gaussian-average.R`.
