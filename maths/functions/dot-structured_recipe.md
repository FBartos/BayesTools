<!-- Generated from the code by maths-pages.R. Edit the block above the function. -->
# Shared sources and inclusion gates for structured terms

`.structured_plan()` compiles the joint law used by JAGS and prior draws.

| | |
| --- | --- |
| Function | `.structured_recipe()` in [R/structured-laws.R](../../R/structured-laws.R) |
| Refers to | [`prior_g()`](prior_g.md), [`prior_ordered()`](prior_ordered.md), [`prior_regularized()`](prior_regularized.md) |
| Referred to by | [`bt_structured_rng()`](bt_structured_rng.md) |
| Name also occurs in | `.structured_plan()` |

## Model and estimand of structured inclusion

Given alternative and null weights $`w_1,w_0>0`$, the baseline term gate
$`D`$ and the vector supplied to the predictor have law

```math
D\sim\mathrm{Bernoulli}(\pi),\quad\pi=w_1/(w_1+w_0),\qquad \beta=D\beta_1+(1-D)\beta_0.
```

Without a null, $`D=1`$. Gates are independent by default. A separate
joint gate prior can supply their states. Shrinkage pools are independent
across branches. Ordered and shared g terms require zero nulls.

## Derivation

1. `.expand_priors()` assigns named terms before the default slope group.
   `.structured_side()` partitions each predictor into the units of
   [`prior_ordered()`](prior_ordered.md), [`prior_regularized()`](prior_regularized.md) or [`prior_g()`](prior_g.md). Each distinct
   owner contributes its normalized source law once to the joint product.
2. `mass` uses $`\mathrm{logit}^{-1}(\log w_1-\log w_0)=\pi`$ once
   per term. A joint prior replaces the product of its gates' reference
   masses $`\pi^D(1-\pi)^{1-D}`$ with one configuration probability.
   JAGS weights the reference law in proportion to joint mass divided by
   reference mass. `dual` selects between branches. Otherwise a closed gate gives zero.
3. Offset the null owners in `right` to keep their scales independent of
   `left`. For shared g, the active set determines the joint Gaussian
   before any coefficients are generated. For ordered terms gate the total.
4. `.structured_plan()` emits the corresponding draws and products.
   `.structured_masks()` flags fixed scales and closed or fixed totals.
   An open ordered increment is fixed if its bounds coincide.

## What must not change

One term has one gate. Sharing a global scale does not tie gate states.
Keep location and scale owners separate.

## Decisions

None recorded

## Checks

`tests/testthat/test-joint-design.R` and `tests/testthat/test-structured-laws.R`.
