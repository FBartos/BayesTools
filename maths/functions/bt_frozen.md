<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Constant sampled coordinates

| | |
| --- | --- |
| Function | `bt_frozen()` in [R/model.R](../../R/model.R) |
| Refers to | none |
| Referred to by | none |
| Name also occurs in | none |

## Model and estimand of the frozen-coordinate diagnostic

For a continuous prior coordinate let $`I`$ contain its included
rows pooled across chains and $`x_r`$ its sampled value, on the logit
scale for sparse beta laws. Flag the coordinate if

```math
|I|\ge\mathrm{minimum}\quad\mathrm{and}\quad x_r=x_{\min I}\ \mathrm{for\ all}\ r\in I.
```

## Derivation

Use `events` to select included rows and compare every value to the first.
The implementation skips points, declared structured atoms and all scalar
mixtures, even wholly continuous ones. Only IDs in `logit_nodes` use
logits, so gated beta coordinates and aliases can appear constant when
their probabilities in `bindings` round to a boundary.

## Decisions

None recorded

## Checks

`tests/testthat/test-r2-budget.R`
