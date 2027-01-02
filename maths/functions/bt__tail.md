<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Normal integral over a positive slope

Supplies the slope factor in [`GaussianAverage::choose()`](bt__GaussianAverage__choose.md).

| | |
| --- | --- |
| Function | `bt::tail()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | [`bt::GaussianAverage::choose()`](bt__GaussianAverage__choose.md), [`bt::budget::log_half_moment()`](bt__budget__log_half_moment.md) |
| Referred to by | none |
| Name also occurs in | `.budget_share_density()`, `.log_smoothed_density()`, `.multiplier_average()`, `.ordered_share_rows()`, `.ordered_sum_law()`, `.resolve_variance_law()`, `.structured_bridge()`, `bt_added_terms()`, `bt_r2_law()`, `bt_restrictions()`, `bt_shape_ordinate()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_allocation_conv.h`, `src/budget_sweep.h`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_reduced.h`, `src/latent_rows.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp` |

## Model and estimand of the half-line factor

With unit quadratic coefficient and linear term `t` the required
log integral is $`\log\int_0^\infty \sqrt{2/\pi}\exp(tz-z^2/2)\,dz`$.

## Derivation

1. Take moment zero of [`budget::log_half_moment()`](bt__budget__log_half_moment.md).
2. Add $`\log\sqrt{2/\pi}`$ from the normalized half-normal prior.

## What must not change

At zero tilt the log factor is zero. Keep the factor of two.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-average.R`.
