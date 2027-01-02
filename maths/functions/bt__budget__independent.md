<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Independent Student proposal for one coordinate

Updates a coefficient or scale given all other coordinates.

| | |
| --- | --- |
| Function | `bt::budget::independent()` in [src/budget_sweep.h](../../src/budget_sweep.h) |
| Refers to | [`bt::budget::slice()`](bt__budget__slice.md) |
| Referred to by | [`bt::ReducedSampler::coefficient()`](bt__ReducedSampler__coefficient.md), [`bt::ReducedSampler::scale()`](bt__ReducedSampler__scale.md) |
| Name also occurs in | `.check_term_priors()`, `.column_axes()`, `.design_codes()`, `.design_contrasts()`, `.design_shift_rows()`, `.factor_contrast()`, `.law_contrast()`, `.r_coding()`, `.structured_side()`, `bt_factor_contrasts()`, `bt_gate_dilution()`, `bt_original_designs()`, `bt_restrictions()`, `contr.independent()`, `src/bt_allocation_conv.h`, `src/bt_bridge_core.h`, `src/bt_covariance_factors.h`, `src/bt_sampler_plan.h`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/jags-console.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/mode-jumps.cpp`, `src/nested_intercepts.h`, `src/normal-sweep.cpp`, `src/normal_sweep.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row_nodes.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of the scalar independence step

For the caller's log density $`D(x)`$ in the sampled coordinate,
leave $`e^{D(x)}/\int e^{D(u)}\,du`$ invariant.

## Derivation

**Step 1.** From `start` use symmetric differences to estimate slope and negative
curvature $`c`$. Capped steps of slope divided by $`c`$ give
`mode` $`m`$. If the mode or either five-width probe is outside
support, use [`budget::slice()`](bt__budget__slice.md) with the initial width.

**Step 2.** Otherwise set $`s=1.05/\sqrt c`$. Dividing a standard normal by the
root mean square of five others gives a Student draw. Shift and scale
to propose $`y`$ with density

```math
q(y)=\{s\sqrt5\,\mathrm B(1/2,5/2)\}^{-1}[1+(y-m)^2/(5s^2)]^{-3}.
```

**Step 3.** `log_t` drops the common constant. Accept with probability
$`\min(1,e^{D(y)-D(x)}q(x)/q(y))`$, balancing both directions.

## What must not change

The starting values and choice of kernel must be independent of `x`
given the other coordinates. Bounds still apply to the proposed draw.

## Decisions

None recorded

## Checks

* `tests/testthat/test-gaussian-sampler.R`
