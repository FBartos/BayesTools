<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint prior of the group innovations

`dbtnormals` supplies the stochastic effects in [`.rows_code()`](dot-rows_code.md).

| | |
| --- | --- |
| Function | `bt::rows::Normals::logDensity()` in [src/row_nodes.h](../../src/row_nodes.h) |
| Refers to | [`.rows_code()`](dot-rows_code.md) |
| Referred to by | none |
| Name also occurs in | `src/effect-moves.cpp`, `src/gaussian-nodes.cpp`, `src/jags-target.cpp`, `src/latent_shape.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row_nodes.h`, `src/samplers.cpp` |

## Model and estimand of the JAGS innovation vector

For $`K`$ independent standard normal innovations, draw the vector
or return its normalized joint log density at `x`.

## Derivation

**Step 1.** `len[0]` gives $`K`$. `randomSample` draws one independent
standard normal per entry, with groups varying fastest.

**Step 2.** Sum the scalar log densities, including `kLogTwoPi` in each.

```math
\log\varphi_K(x)=-\tfrac12\left(x^\top x+K\log(2\pi)\right).
```

## What must not change

The indices specify length only. Loadings act in the predictor.
There is no scale Jacobian in innovation coordinates and no prior
contribution to the observed deviance.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-maths-row-gates.R`
