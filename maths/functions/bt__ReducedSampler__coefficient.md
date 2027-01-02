<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Direct coefficient update

| | |
| --- | --- |
| Function | `bt::ReducedSampler::coefficient()` in [src/reduced-sampler.cpp](../../src/reduced-sampler.cpp) |
| Refers to | [`bt::ReducedSampler::coefficient_density()`](bt__ReducedSampler__coefficient_density.md), [`bt::budget::independent()`](bt__budget__independent.md) |
| Referred to by | none |
| Name also occurs in | `.bind_samplers()`, `.check_gaussian_parts()`, `.gaussian_average_plan()`, `.program_env()`, `bt_node_law()`, `bt_r2_atoms()`, `bt_r2_budget()`, `bt_r2_law()`, `bt_r2_probability()`, `bt_regression()`, `bt_sampler_program()`, `src/bt_covariance_factors.h`, `src/bt_sampler_plan.h`, `src/budget-sweep.cpp`, `src/budget_sweep.h`, `src/effect-moves.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/jags-console.cpp`, `src/joint_gates.h`, `src/nested_intercepts.h`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of direct coefficient update

Given the other standardized coefficients, update coordinate $`x`$ with $`e_c=u x`$, `unit` $`u`$, under its direct or linked prior and a reduced Gaussian
likelihood.

## Derivation

1. The residual linear term is `pull` $`=g_c-\sum_{j\ne c}P_{cj}e_j`$. Completing
   the square gives mean $`\mathrm{pull}/(uP_{cc})`$ and precision
   $`u^2P_{cc}`$.
2. Add [`coefficient_density()`](bt__ReducedSampler__coefficient_density.md) to this quadratic. [`budget::independent()`](bt__budget__independent.md) corrects
   its Student proposal with the target and reverse density or takes a slice.

## What must not change

A numerical failure to resolve the curvature cannot be treated as zero information.

## Decisions

None recorded

## Checks

`tests/testthat/test-gaussian-sampler.R` and `tests/testthat/test-r2-sampler.R`.
