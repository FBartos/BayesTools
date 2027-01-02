<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Positive conditional normal draw

Draws the standardized slope for [`GaussianAverage::coefficients()`](bt__GaussianAverage__coefficients.md).

| | |
| --- | --- |
| Function | `bt::positive()` in [src/gaussian-average.cpp](../../src/gaussian-average.cpp) |
| Refers to | [`bt::GaussianAverage::coefficients()`](bt__GaussianAverage__coefficients.md) |
| Referred to by | none |
| Name also occurs in | `.gaussian_vector()`, `.law_parameters()`, `.moment_jags()`, `.rows_code()`, `.sampler_positive()`, `bt_gate_sum()`, `bt_gaussian_sampler()`, `bt_group_loglik()`, `bt_row_loglik()`, `random_sd_source()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_allocation_conv.h`, `src/bt_bridge_core.h`, `src/bt_sampler_plan.h`, `src/bt_summaries.h`, `src/budget_sweep.h`, `src/effect-law.cpp`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/group_quadrature.h`, `src/jags-console.cpp`, `src/latent_rows.h`, `src/latent_shape.h`, `src/log_gamma_mixture.h`, `src/mode-jumps.cpp`, `src/normal-sweep.cpp`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row_families.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the positive slope

Conditional on its branch, gates, scales and mixing precision, the
standardized slope has distribution $`N(t,1)`$ restricted to positive values.

## Derivation

1. For nonnegative `t` reject nonpositive normal draws directly.
2. Otherwise draw `z` from an exponential of rate
   $`a=(\sqrt{t^2+4}-t)/2`$. Dividing the target by that proposal gives
   a constant times $`\exp(-(z-t-a)^2/2)`$.
3. Its maximum occurs at $`z=t+a>0`$. Accept when twice an independent
   unit exponential exceeds the squared distance to this maximum.

## What must not change

Use the positive tail even when the fitted direction is negative.

## Decisions

None recorded

## Checks

RoBMA's `tests/testthat/test-gaussian-average.R` checks the slope means.
