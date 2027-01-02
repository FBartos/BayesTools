<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Normal proposal with a precision factor

Store the center, quadratic and normalizing constant together.

| | |
| --- | --- |
| Function | `bt::Normal::set()` in [src/mode-jumps.cpp](../../src/mode-jumps.cpp) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | `.conditional_priors()`, `.decompose_pairs()`, `.design_combinations()`, `.design_joint()`, `bt_grid()`, `inst/include/BayesTools_cpp20.hpp`, `src/bt_allocation_conv.h`, `src/bt_sampler_plan.h`, `src/budget_sweep.h`, `src/deleted_rows.h`, `src/effect-moves.cpp`, `src/gate-dilution.cpp`, `src/gaussian-average.cpp`, `src/gaussian-nodes.cpp`, `src/gaussian_joint.h`, `src/gaussian_reduced.h`, `src/jags-console.cpp`, `src/joint_gates.h`, `src/latent_rows.h`, `src/latent_shape.h`, `src/mode-jumps.cpp`, `src/normal_sweep.h`, `src/reduced-sampler.cpp`, `src/row-families.cpp`, `src/row_families.h`, `src/row_updates.h`, `src/samplers.cpp` |

## Model and estimand of normal proposal with a precision factor

Given a cell, `precision` is $`Q=LL^\top`$ and `mean` is $`m`$. At scale
$`s`$ the Gaussian proposal has covariance $`s^2Q^{-1}`$.

## Derivation

1. `cholesky()` subtracts earlier row products before taking each diagonal
   square root. A failed factorization refuses this approximation.
2. Store $`\sum_j\log L_{jj}-p\log(2\pi)/2`$ as `constant`.
   `Normal::square()` computes $`\|L^\top(u-m)\|^2`$.
3. `Normal::draw()` solves $`L^\top(u-m)=s\,e`$ for independent standard
   normals $`e`$. The log density subtracts $`p\log s`$ and the quadratic
   divided by $`2s^2`$.

## What must not change

Use the transpose in both the square and the solve. An empty vector has
density one.

## Decisions

None recorded

## Checks

`tests/testthat/test-generic-samplers.R` and
`tests/testthat/test-clustered-jumps.R`
