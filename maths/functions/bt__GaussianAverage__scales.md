<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional SD, share and correlation

Updates the variance coordinates before restoring innovations.

| | |
| --- | --- |
| Function | `bt::GaussianAverage::scales()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | [`bt::GaussianAverage::integrate()`](bt__GaussianAverage__integrate.md) |
| Referred to by | [`bt::GaussianAverage::update()`](bt__GaussianAverage__update.md) |
| Name also occurs in | `.configuration_laws()`, `.sampler_normal()`, `bt_continuous_support()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_covariance_factors.h`, `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/group_quadrature.h`, `src/jags-console.cpp`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row_families.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the variance slice

Condition on `beta` and the indicators. The SD has half-normal precision
`prior[D]`. Shares and any free correlation are uniform on their supports.
Group innovations remain integrated out.

## Derivation

**Step 1.** With all gates off the likelihood is constant in these coordinates,
so draw their priors.

**Step 2.** Otherwise [`GaussianAverage::integrate()`](bt__GaussianAverage__integrate.md) returns residuals and precisions
at the candidate. The log density up to a constant is

```math
\tfrac12[-\tau^2\,\mathrm{prior}[D]+\sum_i(\log w_i-w_i r_i^2)].
```

**Step 3.** For each coordinate draw `level` by subtracting a unit exponential,
randomize the initial bracket and the split of the stepping budget,
then shrink rejected intervals towards `start` until inside the slice.

## What must not change

Use the original coordinates without a log-scale Jacobian. Retain the precision determinant.

## Decisions

None recorded

## Checks

RoBMA's `tests/testthat/test-gaussian-average.R` checks the two-arm model.
