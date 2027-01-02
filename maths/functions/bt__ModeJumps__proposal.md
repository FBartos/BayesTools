<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Mixture density of global parameters

Score a draw from the fitted cell law with all mixture components
marginalized.

| | |
| --- | --- |
| Function | `bt::ModeJumps::proposal()` in [src/mode-jumps.cpp](../../src/mode-jumps.cpp) |
| Refers to | [`bt::ModeJumps::set_others()`](bt__ModeJumps__set_others.md) |
| Referred to by | [`bt::ModeJumps::set_others()`](bt__ModeJumps__set_others.md) |
| Name also occurs in | `.bridge_estimate()`, `.bridge_solve()`, `.bridge_uncertainty()`, `bt_ordinate()`, `bt_ordinate_plan()`, `inst/include/BayesTools_api.h`, `src/api.cpp`, `src/bt_bridge_core.h`, `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian_joint.h`, `src/jags-console.cpp`, `src/jags-target.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/mode-jumps.cpp`, `src/nested_intercepts.h`, `src/normal_sweep.h`, `src/orbit.h`, `src/polya_gamma.h`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of mixture density of global parameters

Let $`N_s`$ denote the fitted normal on `u` in dimension $`p`$ with SDs
multiplied by $`s`$. For one-sided coordinates $`H`$, let $`R`$ index
the rest and $`p_i^*`$ be transformed prior densities. The proposal within
the cell is

```math
q(u)=0.85N_1(u)+0.10N_2(u)+0.05N_{1,R}(u_R)\prod_{i\in H}p_i^*(u_i).
```

## Derivation

1. `ModeJumps::draw()` picks one component. The broad draw doubles a normal
   deviation, so subtract $`p\log 2`$ and divide `square` by eight in its
   log density.
2. The prior component draws `half` in graph units and transforms them. Draw
   `rest` independently from [`ModeJumps::set_others()`](bt__ModeJumps__set_others.md). With no half lines,
   add its weight to the narrow normal.
3. Combine all components by `log_sum()` for both endpoints. In dimension
   zero return log density zero.

## What must not change

Use the marginal of the remaining coordinates, including correlations among
them. Retain the Jacobian on the prior draw.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R` and
`tests/testthat/test-clustered-jumps.R` and `maths/checks/jump-identities.py`
