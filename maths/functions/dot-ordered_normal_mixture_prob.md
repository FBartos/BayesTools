<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Conditional normal integrals for ordered contrasts

[`.ordered_eval_component()`](dot-ordered_eval_component.md) averages over one common allocation.

| | |
| --- | --- |
| Function | `.ordered_normal_mixture_prob()` in [R/ordered-simplex.R](../../R/ordered-simplex.R) |
| Refers to | [`.ordered_eval_component()`](dot-ordered_eval_component.md) |
| Referred to by | [`.ordered_eval_component()`](dot-ordered_eval_component.md) |
| Name also occurs in | `.ordered_eval_component()` |

## Model and estimand of a normal mixture

Given shares $`W`$, independent untruncated normal totals $`T_j`$ and
a normal scalar sum give a normal contrast with mean $`m(W)`$ and
variance $`v(W)>0`$. Its density at $`x`$ is

```math
E_W[\phi((x-m(W))/\sqrt{v(W)})/\sqrt{v(W)}].
```

## Derivation

Replace the expectation by the sum of conditional densities at the
nodes with weights `w_k`. Average each normal tail with the same weights.

## What must not change

Use the conditional SD and the original integration weights.

## Decisions

None recorded

## Checks

`tests/testthat/test-ordinates.R`.
