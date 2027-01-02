<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Finite conditional with optional location transport

Enumerate a branch or indicator for [`Kernel::sweep()`](bt__Kernel__sweep.md).

| | |
| --- | --- |
| Function | `bt::Kernel::finite()` in [src/samplers.cpp](../../src/samplers.cpp) |
| Refers to | [`bt::Kernel::fit_working_chart()`](bt__Kernel__fit_working_chart.md), [`bt::Kernel::sweep()`](bt__Kernel__sweep.md) |
| Referred to by | [`bt::GaussianWhitening::apply()`](bt__GaussianWhitening__apply.md), [`bt::Kernel::fit_working_chart()`](bt__Kernel__fit_working_chart.md), [`bt::Kernel::sweep()`](bt__Kernel__sweep.md) |
| Name also occurs in | `.bt_component_open_limit()`, `.gaussian_average_plan()`, `.jump_plan()`, `.law_scalar()`, `.multiplier_average()`, `bt_ordinate()`, `bt_row_loglik()`, `bt_sampler_program()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_allocation_conv.h`, `src/bt_bridge_core.h`, `src/bt_summaries.h`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/group_quadrature.h`, `src/jags-console.cpp`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the transported gate probabilities

At fixed other nodes let $`F_g(x)`$ be the full or surrogate joint
conditional for state $`g`$, including prior odds. Given common
coordinates $`u`$ and invertible maps $`x=T_g(u)`$, the conditional
mass is proportional to $`F_g(T_g(u))|\det T'_g(u)|`$.

## Derivation

1. For branch levels starting at one, hold `center` equal to the
   intercept plus `shift` of the active slopes. Subtract the new shift
   to invert. The translation has unit Jacobian. A plain readout uses
   the original coordinates.
2. For a binary indicator, optionally hold fixed the normal coordinates
   of [`Kernel::fit_working_chart()`](bt__Kernel__fit_working_chart.md). Subtract the active predictor and
   any cluster contribution from `offset` first. Invert the current
   map to form `moves`, then translate innovations by the difference
   of the two cluster means. This triangular translation contributes
   a unit determinant.
3. Add `jacobian` to the open log score. Normalize `lp` after subtracting
   its maximum and draw a state. The reverse probability is the old
   state's mass in this same list. Multiplying by the corresponding
   target mass gives a symmetric product.
4. `FiniteReadout` stores normalized probabilities at transition time
   before the draw, outside adaptation.

## What must not change

Include all priors and use the same common coordinates both ways.
The working normal only defines a map, even for nonnormal outcomes.

## Decisions

None recorded

## Checks

* `tests/testthat/test-generic-samplers.R`
* `tests/testthat/test-cpp20-abi-codec.R`
* `RoBMA/tests/testthat/test-corrected-sampler.R`
* `maths/checks/sampler-maps.py`
