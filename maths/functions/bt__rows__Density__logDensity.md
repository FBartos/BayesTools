<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Joint log likelihood of the observed rows

`dbtrows` attaches one observation factor to the JAGS graph.

| | |
| --- | --- |
| Function | `bt::rows::Density::logDensity()` in [src/row_nodes.h](../../src/row_nodes.h) |
| Refers to | [`.rows_code()`](dot-rows_code.md), [`bt::rows::Data::gather()`](bt__rows__Data__gather.md), [`bt::rows::log_density()`](bt__rows__log_density.md) |
| Referred to by | none |
| Name also occurs in | `src/effect-moves.cpp`, `src/gaussian-nodes.cpp`, `src/jags-target.cpp`, `src/latent_shape.h`, `src/mode-jumps.cpp`, `src/reduced-sampler.cpp`, `src/row_nodes.h`, `src/samplers.cpp` |

## Model and estimand of the JAGS row score

Given the realized predictors and scalars of [`.rows_code()`](dot-rows_code.md), return
the joint log likelihood of the responses with its order factor
$`C`$. The observed zero is a placeholder. The node contributes
$`-2\ell`$ to the deviance and returns $`\ell`$ to JAGS.

## Derivation

**Step 1.** [`bt::rows::Data::gather()`](bt__rows__Data__gather.md) assembles the parameters from `par[0]`
and `par[1]` using the links and sources in `par[2]`.

**Step 2.** For row log density or log mass $`\ell_i`$ on the response scale,
[`bt::rows::log_density()`](bt__rows__log_density.md) omits the data constant $`c_i`$.
[`.rows_code()`](dot-rows_code.md) packs $`c_i+1_{i=1}\log C`$ in `data.constant`.

```math
\ell=\sum_i[(\ell_i-c_i)+c_i]+\log C.
```

## What must not change

Keep all constants for every density mode. Add the threshold factor
once, even on replay. The innovation prior belongs to another node.
An undefined sum gives log score $`-\infty`$.

## Decisions

None recorded

## Checks

* `tests/testthat/test-rows.R`
* `tests/testthat/test-maths-likelihood-kernels.R`
